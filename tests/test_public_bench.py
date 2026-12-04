"""Tests for the public-benchmark arms, one per way this has gone wrong or could.

Run with `python3 -m pytest tests/test_public_bench.py`. Nothing here touches a real
index: what is under test is whether a set is built, a leak is caught and an undeclared
dataset is refused. Every synthetic case has an answer known before the code is run,
because checking a metric against its own output on real data proves nothing.

**The assertions that matter most are the negatives.** An undeclared dataset must raise,
an undeclared release must raise, an index truncation that removes nothing must raise, and
an arm declaring itself clean while measuring leaky must stop the report. That last one is
not hypothetical: VirSorter2's deposited `non-RefSeq` RNA contigs - the authors' own word -
measure 100% near-exact against a RefSeq viral index truncated to 2024, because they were
curated into RefSeq after that paper published. The declaration was a hypothesis and it
was wrong, which is why the check exists.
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

import public_benchmarks  # noqa: E402
import public_bench_sets as sets  # noqa: E402
import public_bench_report as report  # noqa: E402


# --------------------------------------------------------------------------- declarations

def test_every_declared_dataset_carries_what_a_reader_needs():
    doc = json.loads((ROOT / "experiments/public_benchmarks.json").read_text())
    assert doc["datasets"], "the file declares no datasets"
    for name, entry in doc["datasets"].items():
        for field in ("source", "licence", "labels", "basis", "leak"):
            assert field in entry, f"{name} has no {field}"
        for cls in entry["leak"]:
            assert cls in doc["leak_classes"], f"{name}: undeclared leak class {cls}"


def test_an_undeclared_dataset_raises_rather_than_being_assumed_clean():
    with pytest.raises(public_benchmarks.UndeclaredDataset):
        public_benchmarks.dataset("imgvr_v4")


def test_an_undeclared_release_raises_because_the_cutoff_is_the_whole_split():
    with pytest.raises(public_benchmarks.UndeclaredDataset):
        public_benchmarks.release_used("210")
    # And the three that ARE used each say why, in the file and not in the code.
    for rel in ("97", "222", "238"):
        assert len(public_benchmarks.release_used(rel)) > 30


def test_the_corrected_leak_is_on_the_record_not_only_in_a_report():
    """The one measurement that contradicted a declaration has to live in the declaration.

    If a later session reads only `experiments/public_benchmarks.json`, it must find out
    that `non-RefSeq` is a 2020 statement. A correction that lives only in a REPORT.md is
    a correction the next caller of this module will not see.
    """
    entry = public_benchmarks.dataset("vs2_nonrefseq")
    assert "measured_leaky_for_hapax" in entry["leak"]
    assert entry["leak_declared_was"] == ["clean_for_hapax"]
    assert "100%" in entry["leak_correction"]


# ------------------------------------------------------------------------------- catalogs

def _catalog(tmp_path: Path, name: str, rows: list[tuple[str, str]]) -> Path:
    p = tmp_path / name
    p.write_text("".join(f"{acc}\t{tax}\tOrganism\t100\n" for acc, tax in rows))
    return p


def test_a_catalog_with_no_proteins_raises_instead_of_building_an_empty_index():
    """A filter or a prefix that is wrong gives an empty set, and every downstream arm
    would then be empty while the directory still looks built."""
    import tempfile
    with tempfile.TemporaryDirectory() as d:
        p = _catalog(Path(d), "only_genomic.tsv", [("NC_000001.1", "10239")])
        with pytest.raises(SystemExit):
            sets.read_catalog(p)


def test_versions_are_stripped_so_a_curation_edit_is_not_a_new_virus(tmp_path):
    """`NC_001417.2` present now and `NC_001417.1` at the cutoff is ONE record.

    Treating the version bump as a new deposition would invent queries out of curation
    edits, and every one of them would be a near-exact match to its own older version -
    which is to say the time split would leak, quietly, in the flattering direction.
    """
    old = _catalog(tmp_path, "old.tsv",
                   [("NC_001417.1", "12022"), ("YP_000001.1", "12022")])
    new = _catalog(tmp_path, "new.tsv",
                   [("NC_001417.2", "12022"), ("NC_999999.1", "99999"),
                    ("YP_000001.2", "12022")])
    g_old, p_old, _ = sets.read_catalog(old)
    g_new, p_new, _ = sets.read_catalog(new)
    assert g_new - g_old == {"NC_999999"}, "the version bump leaked in as a new query"
    assert p_new == p_old | set(), "the protein's version bump made it a new protein"


# ------------------------------------------------------------------------ index truncation

def _faa(path: Path, accs: list[str]) -> Path:
    path.write_text("".join(f">{a} some protein [Virus sp.]\nMKV{'A' * 30}\n" for a in accs))
    return path


def test_truncation_keeps_exactly_the_accessions_the_release_held(tmp_path):
    src = _faa(tmp_path / "index.faa", ["YP_1.1", "YP_2.1", "YP_3.2"])
    out = tmp_path / "trunc.faa"
    stats = sets.truncate_index(src, {"YP_1", "YP_3"}, out)
    assert (stats["kept"], stats["dropped"]) == (2, 1)
    kept = {h.split()[0] for h, _ in sets.read_fasta(out)}
    assert kept == {"YP_1.1", "YP_3.2"}


def test_a_truncation_that_removes_nothing_raises(tmp_path):
    """Otherwise a mis-spelled accession set produces the CURRENT index under a past
    release's name, and every number measured against it is the leaky number wearing the
    leak-free label."""
    src = _faa(tmp_path / "index.faa", ["YP_1.1", "YP_2.1"])
    with pytest.raises(SystemExit):
        sets.truncate_index(src, {"YP_1", "YP_2"}, tmp_path / "out.faa")


def test_a_truncation_that_removes_everything_raises(tmp_path):
    src = _faa(tmp_path / "index.faa", ["YP_1.1"])
    with pytest.raises(SystemExit):
        sets.truncate_index(src, {"ZZ_9"}, tmp_path / "out.faa")


# ----------------------------------------------------------------------------- fragmenting

def test_a_sequence_shorter_than_the_band_is_labelled_whole_not_padded():
    """A band's denominator must never be a silent mixture of fragments and whole genomes:
    two of the twelve genomes in the earlier panel were 1-2 kb segments, and a 20 kb band
    over them is a whole-genome measurement wearing a 20 kb label."""
    rng = random.Random(1)
    out = sets.fragment({"short": "ACGT" * 100, "long": "ACGT" * 2000}, 1500, rng)
    names = sorted(out)
    assert any("|whole400" in n for n in names)
    assert all(len(s) <= 1500 for n, s in out.items() if "whole" not in n)
    assert len(out["long|b1500|" + names[0].split("|")[-1]]
               if names[0].startswith("long") else next(
                   s for n, s in out.items() if n.startswith("long"))) == 1500


def test_a_fragment_start_is_in_range_and_seeded():
    long = "".join(random.Random(0).choice("ACGT") for _ in range(10000))
    a = sets.fragment({"x": long}, 1000, random.Random(5))
    b = sets.fragment({"x": long}, 1000, random.Random(5))
    assert a == b, "the same seed gave a different fragment"
    (name, seq), = a.items()
    start = int(name.split("|")[-1])
    assert 0 <= start <= 9000 and seq == long[start:start + 1000]


# ----------------------------------------------------------------------------- the leak check

def test_bins_cover_the_whole_range_and_a_missing_hit_gets_its_own_bin():
    assert report.bin_of(None) == report.NO_HIT
    for p in (0.0, 19.9, 20.0, 24.9, 47.7, 47.8, 94.9, 95.0, 100.0):
        assert report.bin_of(p) != report.NO_HIT, p
    assert report.bin_of(100.0) == report.bin_of(99.0)
    assert report.bin_of(19.9) != report.bin_of(20.0)


def test_leak_census_counts_the_index_holding_the_answer_and_nothing_else():
    """Known answer: three of five queries are the index's own protein back.

    The fourth is a genuine remote homologue (40% over 300 aa) and the fifth is a long
    alignment at high identity but only 20 residues - too short to be the same protein,
    and the kind of hit a bare pident threshold would miscount.
    """
    best = {
        "a": {"pident": 100.0, "length": 355, "bitscore": 700, "sseqid": "YP_1",
              "called": True},
        "b": {"pident": 99.1, "length": 120, "bitscore": 240, "sseqid": "YP_2",
              "called": True},
        "c": {"pident": 95.0, "length": 50, "bitscore": 100, "sseqid": "YP_3",
              "called": True},
        "d": {"pident": 40.0, "length": 300, "bitscore": 220, "sseqid": "YP_4",
              "called": True},
        "e": {"pident": 100.0, "length": 20, "bitscore": 55, "sseqid": "YP_5",
              "called": True},
    }
    c = report.leak_census(best, asked=10)
    assert c["near_exact"] == 3, c
    assert c["near_exact_share"] == 0.3
    assert c["with_any_hit"] == 5
    assert c["pident_median"] == 99.1


def test_an_empty_arm_does_not_divide_by_zero_or_report_a_clean_leak():
    c = report.leak_census({}, asked=0)
    assert c["near_exact"] == 0 and c["near_exact_share"] is None
    assert c["pident_median"] is None


def test_rate_distinguishes_a_refusal_from_a_zero():
    """`—` is "the tool's output does not say how much it scored"; `0/0` is "it scored
    nothing". Collapsing them is how an empty table and a search that never ran come to
    look identical."""
    assert report.rate(0, None) == "—"
    assert report.rate(0, 0) == "0/0"
    assert report.rate(1, 2) == "50.0%"


# ------------------------------------------------------------------- the scripts are runnable

@pytest.mark.parametrize("script", ["public_bench_sets.py", "public_bench_labels.py",
                                    "public_bench_tools.py", "public_bench_family.py",
                                    "public_bench_contest.py", "public_bench_report.py"])
def test_each_script_has_a_working_help(script):
    """A script whose argparse is broken fails at the end of a staging run, not the start."""
    p = subprocess.run([sys.executable, str(ROOT / "experiments" / script), "--help"],
                       capture_output=True, text=True)
    assert p.returncode == 0, p.stderr[-2000:]


def test_the_runner_names_every_script_it_needs():
    """The shell runner IS the provenance of this directory, so a script added to the
    family and not wired into it produces results nobody can re-run."""
    runner = (ROOT / "experiments/public_bench_run.sh").read_text()
    for script in ("public_bench_sets.py", "public_bench_labels.py",
                   "public_bench_tools.py", "public_bench_family.py",
                   "public_bench_contest.py", "public_bench_report.py"):
        assert script in runner, f"{script} is not in public_bench_run.sh"


def test_virsorter_group_variable_is_not_named_GROUPS():
    """`GROUPS` is a readonly special array in bash: the assignment fails silently, the
    expansion is `0`, VirSorter2 refuses `--include-groups 0` with one CRITICAL line and
    then runs anyway to a snakemake error four frames down. It cost two restarts once."""
    runner = (ROOT / "experiments/public_bench_run.sh").read_text()
    assert "\nGROUPS=" not in runner
    assert "VSGROUPS=" in runner


def test_genomad_provirus_table_is_not_mistaken_for_the_contig_census(tmp_path):
    """On genome-length input geNomad writes a SECOND aggregated table, for the proviruses
    it excised. The census here is per INPUT SEQUENCE, so the provirus table is the wrong
    one, and taking either at random mixes a per-contig denominator with a per-excision
    one. Before the fix the glob matched both and raised, which is why no run on whole
    genomes had a geNomad column at all.
    """
    from opensource_bench_report import parse_genomad
    agg = tmp_path / "x_aggregated_classification"
    agg.mkdir()
    (agg / "x_aggregated_classification.tsv").write_text(
        "seq_name\tvirus_score\nNC_1\t0.95\nNC_2\t0.10\n")
    (agg / "x_provirus_aggregated_classification.tsv").write_text(
        "seq_name\tvirus_score\nNC_3|provirus_1_900\t0.99\n")
    summ = tmp_path / "x_summary"
    summ.mkdir()
    (summ / "x_virus_summary.tsv").write_text("seq_name\tvirus_score\nNC_1\t0.95\n")
    res = parse_genomad(tmp_path)
    assert res["scored"] == {"NC_1", "NC_2"}, res["scored"]
    assert res["calls"] == {"NC_1"}


def test_the_top_bin_is_labelled_as_a_range_a_reader_can_believe():
    """The bound is 100.01 so that a pident of exactly 100 lands somewhere. Printing that
    as the bin's name puts `95-100.01%` in a table and makes the code look confused about
    what sequence identity can be."""
    assert report.bin_of(100.0) == "95-100%"
    assert report.bin_of(96.5) == "95-100%"
    assert "100.01" not in " ".join(report.bin_of(p) for p in (0, 50, 99, 100))


def test_jaegers_whole_arm_refusal_is_matched_through_its_own_line_wrapping():
    """Jaeger logs through a formatter that wraps its own error text, and the wrap point
    moves with the length of the input path printed beside it. `are < 2000bp` arrives
    split across two lines, so a plain substring match succeeds or fails depending on
    where the FASTA lives - which is how a refusal that should have been recorded as
    `answered: 0` stopped a stage instead.
    """
    import public_bench_tools as tools
    wrapped = ("ERROR [jaeger] predict_legacy.py: 67| all records in\n"
               "    /home/user/stage/sets/arms/timesplit_b1500.fna are\n"
               "    < 2000bp\n")
    assert tools.JAEGER_DECLINED_ALL not in wrapped
    assert tools.JAEGER_DECLINED_ALL in tools._flat(wrapped)


def test_a_rate_over_100_percent_is_refused_not_printed():
    """VirSorter2 reads 535 calls against a 375-sequence scored census on the same arm,
    because the calls come from `final-viral-score.tsv` and the census from
    `iter-0/all.pdg.gff.ftr`. The numerator is not drawn from the denominator, so the
    fraction is not a recall - and `142.7%` is a number a reader has to reverse-engineer
    before distrusting it. `results/dna_arm/` recorded exactly that as a defect.
    """
    assert report.rate(535, 375) == report.NOT_A_SUPERSET
    assert report.rate(375, 375) == "100.0%"
    assert report.rate(374, 375) == "99.7%"


def test_the_contest_reads_the_rule_out_of_its_declaration():
    """The declared key is `the_rule`. Restating the rule in the manifest instead of
    reading it from the file is what the declaration exists to prevent, so the read has to
    be against the real key - a KeyError here stopped a stage, which was the right
    failure."""
    import region_contest
    assert "the_rule" in region_contest.rule()
    contest = (ROOT / "experiments/public_bench_contest.py").read_text()
    assert 'region_contest.rule()["the_rule"]' in contest


def test_every_tool_cache_is_keyed_on_the_work_directory_not_the_out_directory():
    """Jaeger exits 1 with "output file exists" rather than overwriting, so a cache
    predicate read from the log in `--out` desynchronises the moment the same arm is
    re-run under a different `--out`: the predicate says "not done" and Jaeger then
    refuses the work directory it filled itself. That stopped a full re-run. A whole-arm
    refusal writes no table at all, so it leaves a marker beside the work directory
    instead of being inferred from a log that may not be there.
    """
    src = (ROOT / "experiments/public_bench_tools.py").read_text()
    assert 'declined_marker = od / "jaeger_declined_whole_arm.txt"' in src
    assert "done = declined_marker.exists() or any(od.rglob" in src
    # the old predicate, which read the log in --out, must not come back
    assert "done = log.exists() and (" not in src
    # and VirSorter2's reuse is recorded rather than being read as a 12-second run
    assert '"seconds": secs, "reused": done}' in src


def test_a_second_invocation_cannot_silently_drop_the_first_ones_results(tmp_path):
    """The manifest is per INVOCATION. Two invocations sharing one `--out` meant the second
    replaced the first's results while the directory still looked complete - the report
    read 48 of 88 rows and the 40 missing ones were the headline arms. The write refuses
    and names what would be lost, because an arm measured and then dropped from the
    manifest reads exactly like an arm nobody asked about.
    """
    import subprocess
    prior = {"results": {"genomad/timesplit_whole": {"called": 807}}, "arms": {}}
    (tmp_path / "tools_s1.json").write_text(json.dumps(prior))
    src = (ROOT / "experiments/public_bench_tools.py").read_text()
    assert "lost = sorted(set(prior) - set(manifest[\"results\"]))" in src
    assert "raise SystemExit(" in src
    # and the runner must not re-introduce the loop that provoked it
    runner = (ROOT / "experiments/public_bench_run.sh").read_text()
    assert 'for SET in "$CORE" "$REST"' not in runner
    assert "$(mkarm $CORE $REST)" in runner


def test_the_per_bin_cache_is_keyed_on_the_index_date_too():
    """Without the index in the key, `protein_tier` at r222 and at rFAM collide on the same
    arm and the later load wins. It did: the family-held-out arm's per-bin table was a copy
    of r222's, identical to the decimal place, while the two rows' totals differed by 42
    calls. The arm that was supposed to be the hardest one in the directory was reading the
    easiest one's numbers.
    """
    src = (ROOT / "experiments/public_bench_report.py").read_text()
    assert 'ck = (rows[-1]["label"], str(rows[-1]["index"]), arm)' in src
    assert 'calls_cache.get((row["label"], str(row["index"]), arm), set())' in src
    assert 'calls_cache.get((row["label"], arm)' not in src
    # and a per-bin total above the row's own call count must stop the report
    assert 'if binned > row["called"]:' in src


# ------------------------------------------------- the prose must not drift from the outputs

PUBLIC_BENCH = ROOT / "results/public_bench"

#: Every (label, index, arm) -> rate this directory's REPORT.md quotes in prose, with the
#: rate written exactly as the report writes it. This repo has withdrawn claims whose prose
#: drifted from its outputs, and a report that quotes a generated table by hand is exactly
#: where that happens. Asserted against the generated JSON, not against itself.
REPORT_HEADLINES = [
    ("protein_tier", "r222", "timesplit_whole", "97.5%"),
    ("protein_tier", "rFAM", "timesplit_whole", "93.0%"),
    ("protein_tier", "r238", "timesplit_whole", "99.9%"),
    ("genomad", "r222", "timesplit_whole", "86.4%"),
    ("jaeger_default", "r222", "timesplit_whole", "58.0%"),
    ("jaeger_relaxed", "r222", "timesplit_whole", "48.7%"),
    ("genomad", "r222", "timesplit_whole_shuffled", "3.2%"),
    ("protein_tier", "r222", "timesplit_whole_shuffled", "0.0%"),
    ("protein_tier", "r222", "timesplit_b500", "84.3%"),
    ("protein_tier", "r222", "timesplit_b1500", "93.7%"),
    ("protein_tier", "rFAM", "timesplit_b1500", "74.5%"),
    ("genomad", "r222", "timesplit_b500", "16.4%"),
    ("genomad", "r222", "neg_plasmid_b1500", "0.6%"),
    ("protein_tier", "r222", "neg_plasmid_b1500", "38.1%"),
    ("jaeger_relaxed", "r222", "neg_plasmid_b1500", "21.2%"),
    ("virsorter2", "r222", "neg_plasmid_b1500", "11.6%"),
]


@pytest.mark.skipif(not (PUBLIC_BENCH / "report_s1.json").exists(),
                    reason="results/public_bench/ not generated in this tree")
@pytest.mark.parametrize("label,index,arm,quoted", REPORT_HEADLINES)
def test_every_rate_report_md_quotes_is_the_one_the_run_produced(label, index, arm, quoted):
    rep = json.loads((PUBLIC_BENCH / "report_s1.json").read_text())
    match = [r for r in rep["tables"]["tool_arm"]
             if r["label"] == label and str(r["index"]) == index and r["arm"] == arm]
    assert len(match) == 1, f"{label}@{index}/{arm}: {len(match)} rows"
    assert match[0]["rate_of_asked"] == quoted
    assert quoted in (PUBLIC_BENCH / "REPORT.md").read_text()


@pytest.mark.skipif(not (PUBLIC_BENCH / "report_s1.json").exists(),
                    reason="results/public_bench/ not generated in this tree")
def test_the_leak_census_report_md_quotes_is_the_measured_one():
    """The near-exact shares are the directory's most important caveat - a quarter of the
    "unseen" query set is not unseen - so they are the numbers least allowed to drift."""
    rep = json.loads((PUBLIC_BENCH / "report_s1.json").read_text())
    per = rep["leak"]["timesplit_whole"]["per_index"]
    prose = (PUBLIC_BENCH / "REPORT.md").read_text()
    for idx, share, median in (("r238", "98.8%", "100.0"), ("r222", "26.3%", "68.6"),
                               ("r97", "18.7%", "64.5"), ("rFAM", "4.1%", "44.8")):
        assert f"{per[idx]['near_exact_share'] * 100:.1f}%" == share, idx
        assert f"{per[idx]['pident_median']:.1f}" == median, idx
        assert share in prose and median in prose, idx
    # and the arm whose declaration was wrong
    rna = rep["leak"]["nonrefseq_RNA"]["per_index"]
    assert f"{rna['r222']['near_exact_share'] * 100:.1f}%" == "85.5%"
    assert rna["r97"]["near_exact_share"] == 0.0
    assert f"{rna['r97']['pident_median']:.1f}" == "36.1"


@pytest.mark.skipif(not (PUBLIC_BENCH / "report_s1.json").exists(),
                    reason="results/public_bench/ not generated in this tree")
def test_the_report_carries_a_claims_section_in_both_directions():
    """The deliverable was a plain statement of what may and may not be claimed. A report
    with only the first half is the overclaim it was written to prevent."""
    prose = (PUBLIC_BENCH / "REPORT.md").read_text()
    assert "## Claims we can make" in prose
    assert "## Claims we cannot make" in prose
    assert prose.index("## Claims we cannot make") > prose.index("## Claims we can make")
