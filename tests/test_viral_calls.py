"""The viral-call route: the fix for the defect `results/holdout_cascade/` measured.

WHAT IS ASSERTED HERE AND WHY EACH CASE EXISTS. Every one of these is a defect that was
either in the committed code or in the first cut of this change, with a synthetic case whose
answer is known in advance rather than a check of real data against its own output:

  1. An index nobody declared RAISES. Defaulting an undeclared index to background is
     literally how the holdout virus was lost, so the refusal is the feature.
  2. A hit against a viral index at the operating point becomes a call; the same hit against
     a cellular index does not. One index name is the whole difference, which is the fact
     that was available and uncarried.
  3. A contig whose viral hit scores LOWER than its cellular hit is still called. That is
     the second drop: the evidence table kept one row per contig by maximum bitscore over
     every index, so the viral row vanished whenever anything outscored it.
  4. A hit below the operating point is not a call. The route reports what the removal
     removed; it does not lower the bar.
  5. Zero calls from a table with no viral index reads differently from zero calls from a
     table that had one. An empty table and a search that never ran look identical, which is
     this repo's standing rule.
  6. The band is a reading with the identity beside it, and the ladder's boundaries are the
     ones SPEC 5.1 fixed.
  7. The committed holdout evidence yields the withheld genome at its published numbers.
     That is the regression test for the whole change: before it, that contig appeared in no
     output at all.
"""
from __future__ import annotations

import csv
import json
import subprocess
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "experiments"))

import reference_classes  # noqa: E402
import viral_calls  # noqa: E402

HOLDOUT_EVIDENCE = ROOT / "results/holdout_cascade/removal_evidence.tsv"
PROD_EVIDENCE = ROOT / "results/prod_SRR34217566/run_s1/removal_evidence.tsv"


def row(contig, index, bitscore, pident, route="protein", **kw):
    base = {"contig": contig, "contig_nt": "1000", "route": route, "index": index,
            "subject_or_taxon": "SUBJ", "pident": str(pident), "aln_aa": "200",
            "evalue": "1e-40", "bitscore": str(bitscore), "query_coverage": "0.5",
            "tier": "identified_norrna"}
    base.update(kw)
    return base


# ---------------------------------------------------------------- 1. the refusal
def test_an_undeclared_index_raises_rather_than_defaulting_to_background():
    with pytest.raises(reference_classes.UnknownReference) as exc:
        reference_classes.reference_class("some_new_index_nobody_declared")
    assert "reference_classes.json" in str(exc.value)
    # The message has to say what to add, because the cheap answer arriving after the
    # expensive part is the failure mode this refusal is placed early to avoid.
    assert "Add an entry" in str(exc.value)


def test_the_declared_classes_are_the_ones_the_module_reads():
    assert reference_classes.is_viral_reference("viral")
    assert reference_classes.is_viral_reference("viral_holdout")
    assert not reference_classes.is_viral_reference("sprot")
    assert not reference_classes.is_viral_reference("silva")
    # Kraken2 is deliberately NOT a viral class even on a viral database: its row carries a
    # taxid and a confidence, not an identity and a coverage, so it cannot populate a
    # distance. Understating sensitivity is the direction this errs in on purpose.
    assert not reference_classes.is_viral_reference("k2_viral_20210517.d")
    assert reference_classes.reference_class("k2_viral_20210517.d") == "taxonomic_mixed"


# ------------------------------------------------- 2. the index name is the difference
def test_the_same_hit_is_a_call_against_viral_and_not_against_cellular():
    viral, _ = viral_calls.calls_from_rows([row("c1", "viral", 812, 66.5)],
                                           operating_bitscore=50.0)
    cellular, _ = viral_calls.calls_from_rows([row("c1", "sprot", 812, 66.5)],
                                              operating_bitscore=50.0)
    assert [c["contig"] for c in viral] == ["c1"]
    assert cellular == []


# ----------------------------- 3. a lower-scoring viral hit survives a higher cellular one
def test_a_viral_hit_outscored_by_a_cellular_one_is_still_called():
    """The second drop, as its own case.

    Before this change the evidence table kept one row per contig by maximum bitscore over
    every index, so for a contig matching both Swiss-Prot and RefSeq viral the viral row did
    not leave `classify_contigs.py` at all - and declaring the index's class would not have
    recovered it, because there was nothing left to classify. Measured on the real library:
    4,850 of 5,804 viral calls have a higher-scoring Swiss-Prot hit.
    """
    rows = [row("c1", "sprot", 900, 82.0), row("c1", "viral", 300, 44.0)]
    calls, census = viral_calls.calls_from_rows(rows, operating_bitscore=50.0)
    assert [c["contig"] for c in calls] == ["c1"]
    assert calls[0]["index"] == "viral"
    assert calls[0]["bitscore"] == 300.0
    assert census["protein_rows"] == 2


def test_two_viral_indexes_yield_one_call_at_the_better_score():
    rows = [row("c1", "viral", 300, 44.0), row("c1", "viral_holdout", 500, 61.0)]
    calls, census = viral_calls.calls_from_rows(rows, operating_bitscore=50.0)
    assert len(calls) == 1
    assert calls[0]["index"] == "viral_holdout"
    assert census["rows_before_one_per_contig"] == 2
    assert census["contigs_called_viral"] == 1


# ------------------------------------------------- 4. the operating point is not lowered
def test_a_hit_below_the_operating_point_is_not_a_call():
    rows = [row("c1", "viral", 49.9, 66.5)]
    calls, census = viral_calls.calls_from_rows(rows, operating_bitscore=50.0)
    assert calls == []
    assert census["contigs_called_viral"] == 0
    # And it IS reportable one point lower, so the floor is doing the work rather than
    # some other condition.
    calls, _ = viral_calls.calls_from_rows(rows, operating_bitscore=40.0)
    assert len(calls) == 1


def test_a_nucleotide_route_row_is_never_a_call():
    rows = [row("c1", "k2_viral_20210517.d", 0, 0, route="kraken2", confidence="0.3"),
            row("c2", "silva", 0, 0, route="rrna", matching_bases="400")]
    calls, census = viral_calls.calls_from_rows(rows, operating_bitscore=50.0)
    assert calls == []
    assert census["protein_rows"] == 0
    assert census["contigs_identified"] == 2


# -------------------------------- 5. zero is a census, not an empty table
def test_zero_calls_says_whether_a_call_was_possible_at_all():
    no_viral_index, census = viral_calls.calls_from_rows(
        [row("c1", "sprot", 900, 82.0)], operating_bitscore=50.0)
    assert no_viral_index == []
    assert census["no_viral_index_in_this_table"] is True
    assert census["indexes_a_call_could_come_from"] == []

    had_one, census = viral_calls.calls_from_rows(
        [row("c1", "viral", 10, 30.0)], operating_bitscore=50.0)
    assert had_one == []
    assert census["no_viral_index_in_this_table"] is False
    assert census["indexes_a_call_could_come_from"] == ["viral"]


# -------------------------------- 6. the band is a reading, at SPEC 5.1's boundaries
@pytest.mark.parametrize("identity,label", [
    (100.0, "reference or near-reference"),
    (97.0, "reference or near-reference"),
    (96.9, "divergent strain of the named taxon"),
    (90.0, "divergent strain of the named taxon"),
    (89.9, "same genus or thereabouts"),
    (70.0, "same genus or thereabouts"),
    (66.5, "family-level or looser - the subject is a nearest neighbour, "
           "not an identification"),
    (40.0, "family-level or looser - the subject is a nearest neighbour, "
           "not an identification"),
    (39.9, "below any band a name survives"),
    (0.0, "below any band a name survives"),
])
def test_the_band_ladder_is_the_one_spec_51_fixed(identity, label):
    assert reference_classes.band(identity) == label


def test_the_band_warning_travels_with_the_ladder():
    """A reading at 30-45% is a BIGGER claim than a strain, not a smaller one (SPEC 5.1).

    Asserted because the band labels get narrower-sounding as the identity drops, and a
    reader who stops at the word "looser" has read the opposite of what it means.
    """
    assert "BIGGER" in reference_classes.band_warning().upper()


def test_an_identity_with_no_number_under_it_is_not_a_band():
    with pytest.raises(ValueError):
        reference_classes.band(None)


# -------------------------------- 7. the regression: the withheld genome is reported
@pytest.mark.skipif(not HOLDOUT_EVIDENCE.exists(),
                    reason="the holdout evidence is not in this tree")
def test_the_withheld_genome_is_now_a_reported_call_at_its_published_numbers():
    """The whole change, against the one positive this project has.

    `results/holdout_cascade/` measured this contig being removed in tier 1 at 66.5%
    identity over 620 aa at bitscore 812 and appearing in NO output. These are the
    published numbers from that report's own table, and the assertion is that the call
    carries them rather than that some call exists.
    """
    rows = list(csv.DictReader(HOLDOUT_EVIDENCE.open(), delimiter="\t"))
    calls, census = viral_calls.calls_from_rows(rows, operating_bitscore=50.0)
    hit = [c for c in calls if c["contig_nt"] == 3990 and c["subject"] == "YP_010771404.1"]
    assert len(hit) == 1, "the withheld genome's 3,990 nt contig is not in the call list"
    call = hit[0]
    assert call["pident"] == 66.5
    assert call["aln_aa"] == "620"
    assert call["bitscore"] == 812.0
    assert call["query_coverage"] == 0.4624
    assert call["index"] == "viral_holdout"
    assert call["band"].startswith("family-level or looser")
    # Swiss-Prot independently removed the same contig at 36.6% over 456 aa, and that row
    # must NOT be a call: the removal was doubly determined and only one of the two indexes
    # says anything about kind.
    assert census["index_classes"]["sprot"] == "cellular"
    assert census["indexes_a_call_could_come_from"] == ["viral_holdout"]


@pytest.mark.skipif(not PROD_EVIDENCE.exists(),
                    reason="the production run is not in this tree")
def test_the_production_run_had_5804_calls_it_never_reported():
    """The size of the silence, on the run this repo ships as its production pass.

    5,804 is the count `results/opensource_bench/` records for the protein tier over this
    library (5,806 on its own re-run, a two-contig difference out of 45,180), and
    `results/prod_SRR34217566/` reported none of them as anything but background.
    """
    rows = list(csv.DictReader(PROD_EVIDENCE.open(), delimiter="\t"))
    calls, census = viral_calls.calls_from_rows(rows, operating_bitscore=50.0)
    assert census["contigs_called_viral"] == 5804
    assert census["contigs_identified"] == 20738
    # The distance distribution is the point of reporting them: this is not a pile of
    # near-reference material being announced, it is a pile at family-level distance.
    q1, med, q3 = census["identity_percent_quartiles"]
    assert 33.0 < q1 < 35.0 and 40.0 < med < 42.0 and 49.0 < q3 < 52.0
    assert census["by_band"]["family-level or looser - the subject is a nearest "
                             "neighbour, not an identification"] == 2902
    assert census["by_band"]["reference or near-reference"] == 52


@pytest.mark.skipif(not PROD_EVIDENCE.exists(),
                    reason="the production run is not in this tree")
def test_the_cli_writes_the_three_outputs_and_its_provenance(tmp_path):
    out = tmp_path / "vc"
    code = subprocess.run(
        [sys.executable, "-I", str(ROOT / "experiments/viral_calls.py"),
         "--evidence", str(PROD_EVIDENCE), "--out", str(out)],
        capture_output=True, text=True)
    assert code.returncode == 0, code.stderr
    census = json.loads((out / "viral_calls.json").read_text())
    assert census["contigs_called_viral"] == 5804
    rows = list(csv.DictReader((out / "viral_calls.tsv").open(), delimiter="\t"))
    assert len(rows) == 5804
    assert set(rows[0]) == set(viral_calls.CALL_COLUMNS)
    # The vocabulary this run's words came from is pinned by content, not by name: the
    # same argument `script_sha256` is in every manifest for.
    assert census["reference_class_provenance"]["reference_classes_sha256"]
    assert census["provenance"]["script_sha256"]


def test_an_evidence_table_with_an_undeclared_index_refuses_at_preflight(tmp_path):
    ev = tmp_path / "removal_evidence.tsv"
    cols = list(viral_calls.CALL_COLUMNS)
    with ev.open("w") as fh:
        fh.write("contig\tcontig_nt\troute\tindex\tsubject_or_taxon\tpident\taln_aa\t"
                 "evalue\tbitscore\tquery_coverage\ttier\n")
        fh.write("c1\t1000\tprotein\tmystery_index\tS\t66.5\t620\t1e-40\t812\t0.46\tx\n")
    res = subprocess.run(
        [sys.executable, "-I", str(ROOT / "experiments/viral_calls.py"),
         "--evidence", str(ev), "--out", str(tmp_path / "out"), "--preflight"],
        capture_output=True, text=True)
    assert res.returncode != 0, res.stdout
    assert "mystery_index" in (res.stdout + res.stderr)
    assert cols  # the column list is a real list, not an accidentally empty one


# ---------------------------------------------------------------------------
# The tripwire this failure earned. classify_contigs.py now refuses an undeclared index, and
# the end-to-end fixture runs the real cascade over three toy indexes - so a new fixture index
# stops that run. It did, on CI, where kraken2 and minimap2 exist and here they do not, which
# is exactly the kind of failure that must not need the heavy environment to catch. These
# tests read the index names out of the fixture's own build script and assert each one
# resolves, so the fast suite fails instead of the fixture job.
# ---------------------------------------------------------------------------

def test_every_fixture_index_is_declared():
    import re
    import reference_classes
    build = (ROOT / "tests" / "fixtures" / "build_dbs.sh").read_text()
    # `diamond makedb ... --db "$out/<stem>"` and `minimap2 -d "$out/<stem>.mmi"`.
    stems = set(re.findall(r'--db "\$out/([A-Za-z0-9_]+)"', build))
    stems |= set(re.findall(r'-d "\$out/([A-Za-z0-9_]+)\.mmi"', build))
    stems |= set(re.findall(r'--db[= ]"?\$out/([A-Za-z0-9_]+)\.d"?', build))
    assert "prot_known" in stems and "prot_broad" in stems, stems
    for stem in sorted(stems):
        # Raises UnknownReference if a new fixture index was added without declaring it.
        assert reference_classes.reference_class(stem) in reference_classes._doc()["classes"], stem


def test_the_fixture_indexes_carry_the_classes_their_contents_require():
    """Not just declared - declared correctly. `prot_known` holds only viral CDS, so it must
    be the one that can produce a call; `prot_broad` is bacterial ORFs and must not."""
    import reference_classes
    assert reference_classes.is_viral_reference("prot_known")
    assert not reference_classes.is_viral_reference("prot_broad")
    assert not reference_classes.is_viral_reference("k2_toy")
    assert reference_classes.reference_class("k2_toy") == "taxonomic_mixed"


def test_the_kraken_fixture_index_name_is_declared_too():
    """The Kraken2 index is named in the end-to-end config rather than in build_dbs.sh's
    makedb lines, so the regex above cannot see it and it needs its own assertion. It is the
    third name CI refused."""
    import reference_classes
    cfg = (ROOT / "tests" / "test_end_to_end.py").read_text()
    assert "k2_toy" in cfg
    assert reference_classes.reference_class("k2_toy")


def test_the_new_class_does_not_make_anything_callable():
    """`mixed_no_taxonomy` exists so an index whose kind depends on the subject record can be
    declared without being approximated as `cellular` or `taxonomic_mixed`. Adding a class
    must not add a route to a call: only `viral` does that, and widening VIRAL_CLASSES is the
    thing this whole file exists to prevent."""
    import reference_classes
    assert reference_classes.VIRAL_CLASSES == frozenset({"viral"})
    assert not reference_classes.is_viral_reference("nt_known")
    assert reference_classes.reference_class("nt_known") == "mixed_no_taxonomy"
    # Every declared class is either viral or not, and exactly one is viral.
    classes = reference_classes._doc()["classes"]
    assert sum(1 for c in classes if c in reference_classes.VIRAL_CLASSES) == 1
    # And every declared index names a class that exists.
    for name in reference_classes.known():
        assert reference_classes.reference_class(name) in classes, name


# ---------------------------------------------------------------------------
# The region contest, as the pipeline applies it. results/region_contest/ measures the rule;
# these assert that viral_calls.py implements the SAME rule from the columns the cascade
# records, and - the part that matters - that an evidence table written before those columns
# existed does not silently become a table where nothing is ever removed.
# ---------------------------------------------------------------------------

def _row(**kw):
    base = {"contig": "c1", "contig_nt": "3000", "route": "protein", "index": "viral",
            "subject_or_taxon": "YP_1", "pident": "66.5", "aln_aa": "620",
            "evalue": "1e-200", "bitscore": "812", "query_coverage": "0.46",
            "qstart": "1", "qend": "1800", "tier": "identified_norrna"}
    base.update(kw)
    return base


def test_a_better_cellular_hit_over_the_region_is_not_a_call():
    rows = [_row(),
            _row(index="sprot", subject_or_taxon="sp|X|Y", bitscore="900",
                 qstart="1", qend="1800", pident="40.0")]
    kept, census = viral_calls.calls_from_rows(rows, operating_bitscore=50.0)
    assert kept == []
    assert census["contigs_called_viral"] == 0
    assert census["region_contest"]["applied"] is True
    assert census["region_contest"]["rows"][
        "removed: a cellular hit explains the region better"] == 1


def test_a_cellular_hit_elsewhere_on_the_contig_does_not_contest():
    rows = [_row(), _row(index="sprot", subject_or_taxon="sp|X|Y", bitscore="900",
                         qstart="2500", qend="2900")]
    kept, census = viral_calls.calls_from_rows(rows, operating_bitscore=50.0)
    assert len(kept) == 1
    assert kept[0]["region_contest"] == "no cellular hit over this region"


def test_the_viral_hit_winning_its_region_records_what_it_beat():
    rows = [_row(), _row(index="sprot", subject_or_taxon="sp|X|Y", bitscore="300",
                         qstart="1", qend="1800")]
    kept, _ = viral_calls.calls_from_rows(rows, operating_bitscore=50.0)
    assert kept[0]["region_contest"] == "the viral hit wins its region"
    assert kept[0]["beat_index"] == "sprot"
    assert kept[0]["beat_bitscore"] == 300.0


def test_a_viral_index_is_never_a_rival():
    """Two viral indexes both hitting is the one-call-per-contig case, not the contest. If a
    viral row could contest, the comparison would be virus-against-virus - which on the
    ladder costs 58 points of r20 RNA retention (results/region_contest/'s control arm)."""
    rows = [_row(), _row(index="viral_holdout", subject_or_taxon="YP_2", bitscore="900",
                         qstart="1", qend="1800")]
    kept, _ = viral_calls.calls_from_rows(rows, operating_bitscore=50.0)
    # Both survive the contest; the better one wins the per-contig reduction.
    assert len(kept) == 1
    assert kept[0]["index"] == "viral_holdout"
    assert kept[0]["region_contest"] == "no cellular hit over this region"


def test_a_row_with_no_span_stands_and_is_counted_as_such():
    """THE COMPATIBILITY CASE, and the one that could hide a regression. Every evidence table
    already committed was written before qstart/qend existed. Those calls must still be
    reported - and the census must say that is why, because `0 removed` and `the contest could
    not run` otherwise look identical."""
    rows = [_row(qstart="", qend=""),
            _row(index="sprot", subject_or_taxon="sp|X|Y", bitscore="9000",
                 qstart="", qend="")]
    kept, census = viral_calls.calls_from_rows(rows, operating_bitscore=50.0)
    assert len(kept) == 1
    assert "no span recorded" in kept[0]["region_contest"]
    assert any("no span recorded" in k for k in census["region_contest"]["rows"])


def test_the_committed_production_table_is_unchanged_because_it_has_no_spans():
    """The 5,804 of results/viral_calls/ must still reproduce from the committed table: it
    predates the columns, so nothing can be contested. A number that moved here would mean the
    contest was guessing at spans it does not have."""
    ev = ROOT / "results" / "prod_SRR34217566" / "run_s1" / "removal_evidence.tsv"
    rows = list(csv.DictReader(ev.open(), delimiter="\t"))
    kept, census = viral_calls.calls_from_rows(rows, operating_bitscore=50.0)
    assert len(kept) == 5804
    assert census["region_contest"]["rows"] == {
        "no span recorded for this row, so the region could not be contested and the call "
        "stands": 5804}


def test_the_contest_parameters_are_imported_from_the_declaration():
    """Not retyped. Two copies drift and only one of them has a report behind it."""
    import region_contest
    assert viral_calls._contest_params() == region_contest.production_point() == (0.5, 0.0)


def test_the_contest_can_be_turned_off_and_says_so():
    rows = [_row(), _row(index="sprot", subject_or_taxon="sp|X|Y", bitscore="900")]
    kept, census = viral_calls.calls_from_rows(rows, operating_bitscore=50.0,
                                               region_contest=False)
    assert len(kept) == 1
    assert census["region_contest"]["applied"] is False
    assert census["region_contest"]["overlap_and_margin"] is None


def test_a_reversed_span_is_refused_not_answered():
    with pytest.raises(ValueError) as e:
        viral_calls.calls_from_rows([_row(qstart="1800", qend="1")],
                                    operating_bitscore=50.0)
    assert "qstart=1800" in str(e.value)


# ----------------------------------------------- 8. arm B, the subject witness (production)
# results/false_call_cut/ measured this rule at 1.56% -> 0.45% on real Kraken2-named
# background. These are the production wiring's own cases, each one a defect the first cut
# of the change had or could have had.
def test_the_witness_removes_a_call_whose_subject_is_a_cellular_protein():
    """The class the census found: a host gene deposited in a viral record. The contig's
    viral hit wins its region - so the contest keeps it - and the subject itself has a
    better cellular explanation than the contig ever found for it."""
    rows = [row("c1", "viral", 100, 90.0, qstart="1", qend="300", sstart="1", send="100")]
    subject_cellular = {"SUBJ": [{"subject": "UBIQUITIN", "bits": 400.0,
                                  "qs": 1, "qe": 100}]}
    calls, census = viral_calls.calls_from_rows(
        rows, operating_bitscore=50.0, subject_cellular=subject_cellular)
    assert calls == []
    assert census["subject_witness"]["applied"] is True
    assert census["subject_witness"]["rows"][
        "removed: the subject has a better cellular explanation"] == 1


def test_the_witness_keeps_a_call_whose_subject_has_no_better_explanation():
    rows = [row("c1", "viral", 400, 90.0, qstart="1", qend="300", sstart="1", send="100")]
    subject_cellular = {"SUBJ": [{"subject": "SOMETHING", "bits": 100.0,
                                  "qs": 1, "qe": 100}]}
    calls, _ = viral_calls.calls_from_rows(
        rows, operating_bitscore=50.0, subject_cellular=subject_cellular)
    assert [c["contig"] for c in calls] == ["c1"]


def test_a_row_with_no_subject_span_stands_and_says_so():
    """The same reasoning as the contest's. An evidence table written before sstart/send
    existed - which is every committed production run - must not silently become a table
    where nothing is ever removed, nor one where everything is."""
    rows = [row("c1", "viral", 100, 90.0, qstart="1", qend="300")]
    subject_cellular = {"SUBJ": [{"subject": "UBIQUITIN", "bits": 400.0,
                                  "qs": 1, "qe": 100}]}
    calls, census = viral_calls.calls_from_rows(
        rows, operating_bitscore=50.0, subject_cellular=subject_cellular)
    assert [c["contig"] for c in calls] == ["c1"]
    assert any("no subject span recorded" in k
               for k in census["subject_witness"]["rows"])


def test_not_supplying_a_subject_search_is_recorded_as_not_applied():
    """A search that never ran and a search that found nothing look identical, so the
    census says which. Without it a run with no witness stage would read as a run where
    the witness removed nothing."""
    rows = [row("c1", "viral", 100, 90.0, qstart="1", qend="300", sstart="1", send="100")]
    calls, census = viral_calls.calls_from_rows(rows, operating_bitscore=50.0)
    assert [c["contig"] for c in calls] == ["c1"]
    w = census["subject_witness"]
    assert w["applied"] is False
    assert w["overlap_and_margin"] is None
    assert w["subjects_with_a_cellular_search"] == 0
    assert list(w["rows"]) == [
        "not applied on this run: no subject-side search was supplied"]


def test_the_witness_point_is_imported_not_retyped():
    """Two copies of a production point drift, and only one of them has a report."""
    import false_call_cut
    declared = false_call_cut.arm_grid("B_subject_witness")["production_point"]
    assert viral_calls._witness_params() == (float(declared["overlap"]),
                                             float(declared["margin_bits"]))
    src = (ROOT / "experiments/viral_calls.py").read_text()
    assert "margin_bits\": 0" not in src and "overlap=0.5" not in src


def test_the_witness_cannot_resurrect_a_call_the_contest_removed():
    """Order matters: the witness runs on what survives, so no arm can keep what another
    already dropped. The contig's cellular rival beats it over the same region."""
    rows = [row("c1", "viral", 100, 90.0, qstart="1", qend="300", sstart="1", send="100"),
            row("c1", "sprot_nonviral", 400, 90.0, qstart="1", qend="300")]
    subject_cellular = {"SUBJ": [{"subject": "SOMETHING", "bits": 10.0,
                                  "qs": 1, "qe": 100}]}
    calls, census = viral_calls.calls_from_rows(
        rows, operating_bitscore=50.0, subject_cellular=subject_cellular)
    assert calls == []
    assert census["region_contest"]["rows"][
        "removed: a cellular hit explains the region better"] == 1


# ------------------------------------------- 8. the witness refuses a ROW, not a contig
#
# `results/dna_gap/` measured what asking the witness about the argmax alone costs: the
# contest returns every region that passed it, the witness saw one of them, and a contig
# whose best row named a subject with a better cellular explanation was dropped whole. The
# bill was charged to DNA, 12.5 points of retention at 20-30% identity against 0.0 of RNA,
# because both gates ask whether a cellular protein explains the sequence better and an RNA
# virus is one polyprotein with no cellular counterpart.
#
# Each case below is a synthetic one whose answer is known in advance, and each is a way the
# fallback could be wrong rather than a re-reading of the arm's own output.
def _witnessable(contig, subject, bits, qstart, qend, sstart, send):
    """One contested viral row with a subject span, which is what the witness needs."""
    return row(contig, "viral", bits, 60.0, subject_or_taxon=subject,
               qstart=str(qstart), qend=str(qend), sstart=str(sstart), send=str(send))


def test_the_witness_falls_back_to_another_region_of_the_same_contig():
    """The Marseillevirus case: the best row is refused, a non-overlapping row is not."""
    rows = [_witnessable("c1", "HOSTLIKE", 300, 1, 300, 1, 100),
            _witnessable("c1", "CAPSID", 200, 1000, 1300, 1, 100)]
    subject_cellular = {"HOSTLIKE": [{"subject": "UBIQUITIN", "bits": 900.0,
                                      "qs": 1, "qe": 100}]}
    calls, census = viral_calls.calls_from_rows(
        rows, operating_bitscore=50.0, subject_cellular=subject_cellular)
    assert [c["subject"] for c in calls] == ["CAPSID"]
    assert census["subject_witness"]["fallback_to_the_next_surviving_row"] is True
    assert census["subject_witness"]["rows"]["rows refused by the witness"] == 1
    # With the fallback off, the same input loses the contig - which is the behaviour
    # results/false_call_cut/ and results/distant_range/ measured, and the reason both
    # numbers stay readable.
    off, off_census = viral_calls.calls_from_rows(
        rows, operating_bitscore=50.0, subject_cellular=subject_cellular,
        witness_fallback=False)
    assert off == []
    assert off_census["subject_witness"]["fallback_to_the_next_surviving_row"] is False


def test_the_witness_falls_back_to_another_subject_over_the_same_region():
    """The Saumarez Reef case, which the declaration predicted could not happen.

    A survivor list is per HSP and not per non-overlapping region, so the fallback reaches
    another index protein over the SAME span. This is the mechanism that recovered an RNA
    genome after `experiments/dna_gap.json` predicted arm A could not touch RNA.
    """
    rows = [_witnessable("c1", "POLY_A", 300, 1, 10000, 1, 3000),
            _witnessable("c1", "POLY_B", 250, 1, 10000, 1, 3000)]
    subject_cellular = {"POLY_A": [{"subject": "CELL_POLYMERASE", "bits": 900.0,
                                    "qs": 1, "qe": 3000}]}
    calls, _ = viral_calls.calls_from_rows(
        rows, operating_bitscore=50.0, subject_cellular=subject_cellular)
    assert [c["subject"] for c in calls] == ["POLY_B"]


def test_the_contig_is_still_refused_when_every_surviving_row_is():
    """The adintovirus case: the fallback is not a way out of the rule.

    If it were, the rule would be unable to fail, which is the defect
    [[cognate-control-must-be-able-to-fail]] records twice over.
    """
    rows = [_witnessable("c1", "INTEGRASE", 300, 1, 300, 1, 100),
            _witnessable("c1", "PROTEASE", 200, 1000, 1300, 1, 100)]
    subject_cellular = {
        "INTEGRASE": [{"subject": "TRANSPOSASE", "bits": 900.0, "qs": 1, "qe": 100}],
        "PROTEASE": [{"subject": "HOST_PROTEASE", "bits": 800.0, "qs": 1, "qe": 100}]}
    calls, census = viral_calls.calls_from_rows(
        rows, operating_bitscore=50.0, subject_cellular=subject_cellular)
    assert calls == []
    assert census["subject_witness"]["rows"][
        "removed: the subject has a better cellular explanation"] == 1
    assert census["subject_witness"]["rows"]["rows refused by the witness"] == 2


def test_the_fallback_changes_nothing_when_the_best_row_is_not_refused():
    """The common case has to be untouched, or the arm is a rewrite and not a fallback."""
    rows = [_witnessable("c1", "CAPSID", 300, 1, 300, 1, 100),
            _witnessable("c1", "TAIL", 200, 1000, 1300, 1, 100)]
    on, _ = viral_calls.calls_from_rows(rows, operating_bitscore=50.0,
                                        subject_cellular={})
    off, _ = viral_calls.calls_from_rows(rows, operating_bitscore=50.0,
                                         subject_cellular={}, witness_fallback=False)
    assert [c["subject"] for c in on] == ["CAPSID"] == [c["subject"] for c in off]


# ---------------------------------------------------------------------------
# The mobile-gene gate, as the pipeline applies it. `results/mobile_gene_gate/` measures
# the rule (plasmid false calls 13.77% -> 10.75% for 2 of 238 real dsDNA phage fragment
# calls, 3.57 points per % lost against the shipped witness's 1.79) and
# `results/mobile_gate_distant/` measures its cost at distance (0.795% of real phage
# fragment calls at `id35`, 0.683% at `id25`, no phage genome losing every call). These
# assert that `viral_calls.py` applies the SAME rule as the fourth stage, and in
# particular the two things a reading of the output caught in the arm scripts: that the
# gate cannot be unable to fire, and that the winning row cannot spare its own call.
# ---------------------------------------------------------------------------

MOBILE = {"PARTITION": ["ParB"]}
VIRION = {"CAPSID": ["Phage_capsid"], "TAIL": ["Phage_tail"]}


def test_a_call_on_a_mobile_gene_with_nothing_else_on_the_contig_is_refused():
    """The rule, in its one-row form: a plasmid partition gene is not a virus."""
    rows = [_witnessable("c1", "PARTITION", 300, 1, 300, 1, 100)]
    calls, census = viral_calls.calls_from_rows(
        rows, operating_bitscore=50.0, mobile_families=MOBILE, virion_families=VIRION)
    assert calls == []
    assert census["mobile_gene_gate"]["applied"] is True
    assert census["mobile_gene_gate"]["rows"][
        "removed: the call rests on a shared mobile gene"] == 1


def test_a_virion_family_elsewhere_on_the_contig_spares_the_call():
    """The other half of the rule, and the half that makes it an abstention.

    The gate refuses a call whose only evidence is a gene that moves between replicons. A
    contig that ALSO names a virion-carrying subject has evidence of a particle, so the
    mobile gene is no longer the whole case and the call stands.
    """
    rows = [_witnessable("c1", "PARTITION", 300, 1, 300, 1, 100),
            _witnessable("c1", "CAPSID", 200, 1000, 1300, 1, 100)]
    calls, census = viral_calls.calls_from_rows(
        rows, operating_bitscore=50.0, mobile_families=MOBILE, virion_families=VIRION)
    assert [c["subject"] for c in calls] == ["PARTITION"]
    assert census["mobile_gene_gate"]["rows"][
        "kept: a virion family elsewhere on the contig"] == 1


def test_the_winning_row_cannot_spare_its_own_call():
    """A control that could not fail, caught before this stage ever ran.

    `_subject_witnessed` returns a COPY of the winning row, so an identity test (`r is not
    call`) is always true and a subject carrying both a mobile and a virion family would
    spare itself - the gate would then be unable to refuse anything whose subject looks
    like a phage protein, which is most of what it is aimed at. The rule is "another row",
    and `_row_key` is what makes "another" mean the position and not the object.
    """
    rows = [_witnessable("c1", "BOTH", 300, 1, 300, 1, 100)]
    calls, census = viral_calls.calls_from_rows(
        rows, operating_bitscore=50.0,
        mobile_families={"BOTH": ["ParA"]}, virion_families={"BOTH": ["Phage_capsid"]})
    assert calls == []
    assert census["mobile_gene_gate"]["rows"][
        "removed: the call rests on a shared mobile gene"] == 1


def test_a_call_whose_subject_carries_no_mobile_family_is_untouched():
    """The common case, which has to cost nothing or the gate is a rewrite."""
    rows = [_witnessable("c1", "CAPSID", 300, 1, 300, 1, 100)]
    calls, census = viral_calls.calls_from_rows(
        rows, operating_bitscore=50.0, mobile_families=MOBILE, virion_families=VIRION)
    assert [c["subject"] for c in calls] == ["CAPSID"]
    assert census["mobile_gene_gate"]["rows"][
        "kept: no mobile family on the called evidence"] == 1


def test_no_library_records_the_gate_as_not_applied_rather_than_removing_nothing():
    """The escape hatch, named in the census, because a zero cannot say which happened.

    A run with no profile library and a run where the gate refused nothing produce the
    same calls; the only difference is this field. That is the defect
    [[hapax-witness-stage-wiring]] records one stage earlier, where one missing config key
    silently reported the pre-witness false-call rate under the post-witness label.
    """
    rows = [_witnessable("c1", "PARTITION", 300, 1, 300, 1, 100)]
    calls, census = viral_calls.calls_from_rows(rows, operating_bitscore=50.0)
    assert [c["subject"] for c in calls] == ["PARTITION"]
    assert census["mobile_gene_gate"]["applied"] is False
    assert census["mobile_gene_gate"]["rows"][
        "not applied on this run: no profile library was staged"] == 1


def test_a_mobile_call_with_only_a_non_virion_row_beside_it_is_still_refused():
    """"Another row" is not enough; the other row has to name a PARTICLE.

    Without this the rule would be "a contig with two viral hits is a virus", which is
    what the plasmid arm's survivors already look like: the mobile gene pool is where the
    13.77% sits, and those contigs carry several mobile genes each.
    """
    rows = [_witnessable("c1", "PARTITION", 300, 1, 300, 1, 100),
            _witnessable("c1", "HYPOTHETICAL", 200, 1000, 1300, 1, 100)]
    calls, census = viral_calls.calls_from_rows(
        rows, operating_bitscore=50.0, mobile_families=MOBILE, virion_families=VIRION)
    assert calls == []
    assert census["mobile_gene_gate"]["rows"][
        "removed: the call rests on a shared mobile gene"] == 1
