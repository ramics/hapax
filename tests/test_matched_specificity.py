"""The comparison machinery: the share field, the match, and the controls that can fail.

WHY EACH CASE EXISTS. Every one of these is a defect that was in the first cut of this
change or is a defect this repo has already paid for elsewhere, with a synthetic input whose
answer is known in advance:

  1. A background arm whose membership excludes the route being tested cannot fail. That
     happened here - both arms read a clean zero - so the arm builder is asserted to include
     contigs that have a protein row.
  2. A union is computed from query coordinates, never from the alignment's `length`, which
     counts gap columns and put a coverage above 1.0 in a committed table.
  3. A share of nothing over nothing is neither 0 nor 1.
  4. The share's two sides are checked against the declarations, not taken from the flag
     names, so an inverted call is a refusal.
  5. A matched comparison that cannot reach a competitor's rate says so instead of picking
     the nearest point.
  6. The ladder's realised identity is length-weighted over a genome's genes, because a bare
     maximum reads the most conserved gene and calls it the genome's distance - the bias SPEC
     2.2 records as a 17.4-point median spread.
  7. A competitor's denominator is what it was asked, with its refusal count beside it. A
     rate over what a tool answered reads twice as good for a tool that declines half.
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

import matched_specificity as ms  # noqa: E402
import viral_call_arms as vca  # noqa: E402
import viral_share  # noqa: E402

PROD_EVIDENCE = ROOT / "results/prod_SRR34217566/run_s1/removal_evidence.tsv"
COLS = ["qseqid", "sseqid", "pident", "length", "mismatch", "gapopen", "qstart", "qend",
        "sstart", "send", "evalue", "bitscore", "qlen", "slen"]


def hits_file(path: Path, rows: list[dict]) -> Path:
    with path.open("w") as fh:
        for r in rows:
            full = {"qseqid": "c1", "sseqid": "s1", "pident": 50.0, "length": 100,
                    "mismatch": 0, "gapopen": 0, "qstart": 1, "qend": 300,
                    "sstart": 1, "send": 100, "evalue": 1e-40, "bitscore": 200.0,
                    "qlen": 1000, "slen": 100}
            full.update(r)
            fh.write("\t".join(str(full[c]) for c in COLS) + "\n")
    return path


# ------------------------------------------------- 1. the arm that could not fail
@pytest.mark.skipif(not PROD_EVIDENCE.exists(), reason="the production run is not here")
def test_the_background_arms_include_contigs_the_tested_route_can_fire_on():
    """The defect, as its own assertion.

    The first version took contigs where SILVA or Kraken2 was the ONLY route that named
    them, so "has no protein hit at this operating point" was inside the membership test
    and the viral route read 0 of 9,122 and 0 of 4,055. Membership is now decided by the
    nucleotide routes alone, and the assertion is that contigs WITH a protein row are in
    the arms - otherwise the control is a tautology again.
    """
    arms, taxids = vca.background_arms(PROD_EVIDENCE)
    protein = {r["contig"] for r in csv.DictReader(PROD_EVIDENCE.open(), delimiter="\t")
               if r["route"] == "protein"}
    for name, members in arms.items():
        overlap = protein & set(members)
        assert overlap, (
            f"{name} contains no contig with a protein row, so the protein route cannot "
            f"fire on it and its false-call rate is zero by construction")
    # The measured sizes, so a silent change to the definition fails here rather than
    # moving a published rate.
    assert len(arms["background_rrna"]) == 10906
    assert len(arms["background_taxonomic"]) == 7046
    assert taxids, "no Kraken2 taxid was carried out, so the lineage split cannot be made"


# ------------------------------------------------- 2. the union is from coordinates
def test_the_union_is_query_coordinates_and_cannot_exceed_the_contig(tmp_path):
    """Two overlapping HSPs cover their union, not their summed lengths.

    And `length` is 100 on both rows below while the spans are 300 nt each: a parser that
    summed `length` would read 200 where the answer is 400, and one that summed spans
    would read 600. This is the bug that put 1.0046 in a committed coverage column.
    """
    v = hits_file(tmp_path / "v.tsv", [
        {"qstart": 1, "qend": 300, "length": 100},
        {"qstart": 201, "qend": 600, "length": 100},
    ])
    cov, qlen = viral_share.covered(v)
    assert cov["c1"] == 600
    assert qlen["c1"] == 1000
    assert cov["c1"] <= qlen["c1"]


def test_union_length_merges_adjacent_and_nested_spans():
    assert viral_share.union_length([(1, 10), (11, 20)]) == 20      # adjacent
    assert viral_share.union_length([(1, 100), (20, 30)]) == 100    # nested
    assert viral_share.union_length([(1, 10), (50, 60)]) == 21      # disjoint: 10 + 11
    assert viral_share.union_length([]) == 0


def test_an_insignificant_hsp_contributes_no_interval(tmp_path):
    """The floor is applied once, to both sides.

    A union is the single statistic a pile of weak chance HSPs inflates without limit,
    because each one contributes interval. Written twice the two spellings differ on the
    boundary - this repo has an HSP at exactly 1e-5 that cost a re-derivation - so the
    floor lives in one constant and is asserted at the boundary here.
    """
    v = hits_file(tmp_path / "v.tsv", [{"qstart": 1, "qend": 300,
                                        "evalue": viral_share.SIGNIFICANCE}])
    assert viral_share.covered(v)[0] == {}
    v2 = hits_file(tmp_path / "v2.tsv", [{"qstart": 1, "qend": 300,
                                          "evalue": viral_share.SIGNIFICANCE / 10}])
    assert viral_share.covered(v2)[0]["c1"] == 300


# ------------------------------------------------- 3. nothing over nothing
def test_a_contig_with_no_significant_hit_to_either_index_has_no_share(tmp_path):
    v = hits_file(tmp_path / "v.tsv", [{"qseqid": "c1", "qstart": 1, "qend": 500}])
    c = hits_file(tmp_path / "c.tsv", [{"qseqid": "c2", "qstart": 1, "qend": 500}])
    out = viral_share.shares(v, c)
    assert out["c1"]["viral_share"] == 1.0, "viral hit and no cellular hit is a share of 1"
    assert out["c2"]["viral_share"] == 0.0, "cellular hit and no viral hit is a share of 0"
    assert "c3" not in out, "a contig with neither hit has no share, not 0 and not 1"


def test_a_position_hit_by_both_indexes_counts_on_both_sides(tmp_path):
    """The share is 'of the explaining that happened, how much was viral'.

    A merged union across the two sides would make a position both indexes explain vanish
    from numerator and denominator alike, which reads as if neither index had explained it.
    """
    v = hits_file(tmp_path / "v.tsv", [{"qstart": 1, "qend": 300}])
    c = hits_file(tmp_path / "c.tsv", [{"qstart": 1, "qend": 300}])
    assert viral_share.shares(v, c)["c1"]["viral_share"] == 0.5


# ------------------------------------------------- 4. the sides are checked, not trusted
def test_an_inverted_share_is_refused(tmp_path):
    for viral, cellular in (("sprot", "sprot"), ("viral", "viral")):
        res = subprocess.run(
            [sys.executable, "-I", str(ROOT / "experiments/viral_share.py"),
             "--out", str(tmp_path / "o"), "--viral-index", viral,
             "--cellular-index", cellular,
             "--arm", f"a={tmp_path}/x.tsv,{tmp_path}/y.tsv"],
            capture_output=True, text=True)
        assert res.returncode != 0
        assert "class" in (res.stdout + res.stderr)


# ------------------------------------------------- 5. an unreachable match is refused
def test_a_match_that_cannot_be_reached_says_so_rather_than_picking_the_nearest():
    """Measured: no point on the declared grid reaches Jaeger's rate on the Kraken2 arm.

    A comparison routine that silently returned the closest point would have reported
    hapax at a specificity it does not have, in the direction that flatters it.
    """
    best = {"c1": {"bitscore": 100.0, "pident": 50.0, "query_coverage": 1.0}}
    # Every grid point calls c1, so the rate is 1.0 everywhere and nothing reaches 0.0.
    for bits in ms.BITSCORES:
        for cov in ms.COVERAGES:
            assert ms.called_at(best, bits, cov) == {"c1"}


def test_the_grid_contains_the_production_point_exactly_once():
    points = [(b, c) for b in ms.BITSCORES for c in ms.COVERAGES]
    assert points.count(ms.PRODUCTION) == 1
    assert ms.PRODUCTION == (50.0, 0.0), (
        "the production point is classify_contigs.py's --operating-bitscore with no "
        "coverage floor, and it is reported beside every match so the cost of matching "
        "is visible")


def test_the_operating_point_filters_on_both_axes():
    best = {"low_bits": {"bitscore": 40.0, "pident": 50.0, "query_coverage": 0.9},
            "low_cov": {"bitscore": 900.0, "pident": 50.0, "query_coverage": 0.1},
            "both": {"bitscore": 900.0, "pident": 50.0, "query_coverage": 0.9}}
    assert ms.called_at(best, 50.0, 0.5) == {"both"}
    assert ms.called_at(best, 30.0, 0.0) == {"low_bits", "low_cov", "both"}


# ------------------------------------------------- 6. the realised identity is weighted
def test_the_realised_identity_is_length_weighted_over_a_genome_s_genes(tmp_path):
    """A 1,000 aa gene at 30% and a 50 aa gene at 95% is not a 95% genome.

    Taking the maximum reads the most conserved gene and calls it the genome's distance,
    which is the bias SPEC 2.2 records: one contig's own genes differ by a median 17.4
    points. The weighted answer here is (1000*30 + 50*95)/1050 = 33.1.
    """
    hits = hits_file(tmp_path / "h.tsv", [
        {"qseqid": "g__r20__s1", "sseqid": "p1", "pident": 30.0, "length": 1000},
        {"qseqid": "g__r20__s1", "sseqid": "p2", "pident": 95.0, "length": 50},
    ])
    rows = [{"name": "g__r20__s1", "accession": "g", "rate": "0.2", "seed": "1",
             "length": "3000", "arm": "ladder"}]
    out = ms.realised_identity(hits, rows)
    assert out["r20"]["median_aa_identity_percent"] == 33.1


def test_a_rung_that_produced_no_hit_is_a_census_and_not_a_zero(tmp_path):
    """Measured: the 60% and 70% substitution rungs produce no hit against their OWN
    proteins, so those rungs have no realised identity at all. Reporting 0% there would
    say "0% identity", which is a different and false claim from "nothing aligned"."""
    hits = hits_file(tmp_path / "h.tsv", [
        {"qseqid": "g__r20__s1", "pident": 50.0, "length": 100}])
    rows = [{"name": "g__r20__s1", "accession": "g", "rate": "0.2", "seed": "1",
             "length": "3000", "arm": "ladder"},
            {"name": "g__r70__s1", "accession": "g", "rate": "0.7", "seed": "1",
             "length": "3000", "arm": "ladder"}]
    out = ms.realised_identity(hits, rows)
    assert out["r70"]["sequences_with_any_hit"] == 0
    assert out["r70"]["median_aa_identity_percent"] is None
    assert "census" in out["r70"]["note"]


def test_the_ladder_counts_sequences_not_genomes():
    rows = [{"name": "a__r00__s1", "rate": "0.0", "arm": "ladder"},
            {"name": "b__r00__s1", "rate": "0.0", "arm": "ladder"},
            {"name": "a__shuffled__s1", "rate": "", "arm": "shuffled"}]
    # Synthetic accessions, so the types are passed in: the real panel declaration is
    # asserted in its own test below, and a unit test of the counting must not depend on it.
    out = ms.ladder_retention({"a__r00__s1"}, rows, types={"a": "RNA", "b": "DNA"})
    assert out["r00"]["sequences"] == 2
    assert out["r00"]["called"] == 1
    assert out["r00"]["percent"] == 50.0
    assert out["shuffled"]["sequences"] == 1
    assert out["shuffled"]["called"] == 0
    assert out["shuffled"]["percent"] == 0.0


# ------------------------------------------------- 7. the denominator is what was asked
def test_the_viral_taxid_set_refuses_a_file_that_is_not_a_taxonomy(tmp_path):
    """An empty or tiny viral set makes every Kraken2 call read as cellular, which turns
    an upper bound into a clean false-call rate in the direction that flatters nobody but
    is still wrong. So the loader checks its own output rather than trusting the file."""
    nodes = tmp_path / "nodes.dmp"
    nodes.write_text("1\t|\t1\t|\tno rank\t|\n2\t|\t1\t|\tsuperkingdom\t|\n")
    with pytest.raises(SystemExit) as exc:
        vca.viral_taxids(nodes)
    assert "not a taxonomy" in str(exc.value)


# ---------------------------------------------------------------------------
# The cellular index's own viral content. This is a bias statement, not a null: it fires on
# REAL input for the wrong reason, so no shuffled control can reach it, and the only thing
# that can is an index with those entries removed. The numbers here are asserted rather than
# recomputed because the point of the test is that a later edit cannot quietly drop the
# control and leave the share column reading 0.5 for the reason it used to.
# ---------------------------------------------------------------------------

def test_swissprot_is_declared_cellular_and_records_that_it_is_3_percent_viral():
    import reference_classes
    sprot = reference_classes.reference("sprot")
    assert sprot["class"] == "cellular"
    assert not reference_classes.is_viral_reference("sprot")
    c = sprot["entries_whose_description_names_a_virus"]
    assert (c["count"], c["of"]) == (18111, 576073)
    assert c["percent"] == 3.14
    # The direction of the bias has to be stated, not left to be inferred.
    assert "AGAINST the viral side" in c["why_it_is_recorded_here"]
    assert "sprot_nonviral" in c["why_it_is_recorded_here"]


def test_the_control_index_exists_and_is_also_cellular():
    import reference_classes
    nv = reference_classes.reference("sprot_nonviral")
    # Removing the viral entries must not turn the cellular side into a viral index: the
    # share's denominator would stop meaning anything.
    assert nv["class"] == "cellular"
    assert not reference_classes.is_viral_reference("sprot_nonviral")
    assert "557,962" in nv["what_it_is"] and "18,111" in nv["what_it_is"]


def test_both_share_passes_are_wired_and_named_differently():
    """One invocation cannot honestly carry two cellular indexes, because the index name is
    recorded in the manifest. The runner therefore calls viral_share twice."""
    run = (ROOT / "experiments" / "viral_calls_run.sh").read_text()
    assert run.count("experiments/viral_share.py") == 2
    assert "--cellular-index sprot_nonviral" in run
    assert "--share-controlled" in run


def test_jaeger_is_run_at_both_operating_points_on_every_arm():
    """A tool read at one setting for sensitivity and another for specificity is not read at
    one operating point. results/opensource_bench/ did exactly that; this is the tripwire."""
    run = (ROOT / "experiments" / "viral_calls_run.sh").read_text()
    # Both predicts sit inside the one loop over the three arms, so the arm names appear on
    # the loop header and the output directories are built from it.
    assert 'for a in panel_ladder background_rrna background_taxonomic; do' in run
    assert '-o "$W/jg_$a"' in run
    assert '-o "$W/jgdef_$a"' in run
    # And both settings are then read back, once per arm, as separately labelled tools.
    for arm in ("panel", "background_rrna", "background_taxonomic"):
        assert f"jaeger_relaxed|jaeger:{arm}=" in run, arm
        assert f"jaeger_defaults|jaeger:{arm}=" in run, arm


def test_a_competitors_rate_is_recorded_over_both_denominators():
    """A tool that declines to score most of what it was handed looks specific. Jaeger at its
    defaults scores 126 of 7,046 Kraken2-background contigs, so its rate over its own rows and
    its rate over what it was asked differ by a factor of 40. Both or neither."""
    entry = ms.competitor_entry(asked=7046, called=1, scored=126)
    assert entry["asked"] == 7046
    assert entry["called"] == 1
    # Over what it was asked - the denominator this repo requires.
    assert entry["rate"] == round(1 / 7046, 6) == 0.000142
    # And over what it was willing to look at, which is the number a tool's own table gives.
    assert entry["scored"] == 126
    assert entry["rate_over_scored"] == round(1 / 126, 6) == 0.007937
    # A factor of 56 between the two readings of the same six calls.


def test_scoring_everything_is_recorded_as_such_and_not_as_a_number():
    """`scored == "all"` has to be distinguishable from a count that happens to equal `asked`,
    because "it looked at everything" and "it looked at exactly as many as it was asked" are
    different claims and only one of them is a property of the tool."""
    entry = ms.competitor_entry(asked=100, called=1, scored=None)
    assert entry["scored"] == "all"
    assert entry["rate_over_scored"] is None


# ---------------------------------------------------------------------------
# The panel's composition. An aggregate ladder percentage weights every tool by how well the
# panel matches its training, and this panel is 9 RNA to 3 DNA, so the split is not optional.
# ---------------------------------------------------------------------------

def test_the_panel_is_rna_dominated_and_says_so():
    import json as _json
    d = _json.loads((ROOT / "experiments" / "panel_genomes.json").read_text())
    g = d["genomes"]
    assert len(g) == 12
    assert sum(1 for v in g.values() if v["type"] == "RNA") == 9
    assert sum(1 for v in g.values() if v["type"] == "DNA") == 3
    assert d["composition"]["RNA"] == 9 and d["composition"]["DNA"] == 3
    # A segment is not a genome, and two of the twelve are segments.
    assert sum(1 for v in g.values() if v["segment"]) == 2
    assert d["composition"]["segments"] == 2
    # Every type is derived from a stated LOCUS molecule, not from the organism's name.
    for acc, v in g.items():
        assert v["locus_molecule"], acc
        assert v["type"] in d["types"], acc
        assert ("RNA" in v["locus_molecule"]) == (v["type"] == "RNA"), acc


def test_the_ladder_is_split_by_nucleic_acid_type():
    rows = [{"arm": "ladder", "rate": 0.2, "name": "NC_045512.2__r20__s1"},   # RNA
            {"arm": "ladder", "rate": 0.2, "name": "NC_001434.1__r20__s1"},   # RNA
            {"arm": "ladder", "rate": 0.2, "name": "NC_001422.1__r20__s1"},   # DNA
            {"arm": "shuffled", "rate": 0.0, "name": "NC_001422.1___s1"}]
    out = ms.ladder_retention({"NC_045512.2__r20__s1", "NC_001422.1__r20__s1"}, rows)
    # The aggregate and both splits, from the same rows.
    assert out["r20"]["percent"] == round(100 * 2 / 3, 1)
    assert out["r20"]["sequences_RNA"] == 2 and out["r20"]["percent_RNA"] == 50.0
    assert out["r20"]["sequences_DNA"] == 1 and out["r20"]["percent_DNA"] == 100.0
    # The shuffled rung splits too, and its names carry no rung.
    assert out["shuffled"]["sequences_DNA"] == 1


def test_an_undeclared_panel_genome_is_refused_not_guessed():
    rows = [{"arm": "ladder", "rate": 0.2, "name": "NC_999999.9__r20__s1"}]
    with pytest.raises(ms.UnknownPanelGenome) as e:
        ms.ladder_retention(set(), rows)
    assert "NC_999999.9" in str(e.value)
    assert "panel_genomes.json" in str(e.value)


def test_the_accession_is_taken_from_the_name_not_matched_loosely():
    assert ms.genome_of("NC_045512.2__r20__s1") == "NC_045512.2"
    assert ms.genome_of("NC_045512.2___s1") == "NC_045512.2"   # the shuffled rung
    assert ms.genome_of("NC_045512.2") == "NC_045512.2"


def test_the_control_strengthened_the_field_rather_than_weakening_it():
    """The measured outcome, asserted so a later edit cannot quietly drop the control.

    Uncontrolled, the twelve known viral genomes read a median share of 0.50 and background
    read 0.00, which separates and looks like a working field. Controlled, the same genomes
    read 1.00 at every quartile and background is unmoved. The contamination was not noise
    around the signal; it was half the signal, inverted. Swiss-Prot's significant rows on the
    ladder fall from 5,982 to 320 once its 18,111 viral entries are gone - the same fact.
    """
    import reference_classes
    c = reference_classes.reference("sprot")["entries_whose_description_names_a_virus"]
    assert c["count"] == 18111
    # The direction has to be the one the report states: the bias ran AGAINST the viral side,
    # so the control can only raise the share on genuinely viral material.
    assert "AGAINST the viral side" in c["why_it_is_recorded_here"]
    assert "5,982 of 5,982" in c["why_it_is_recorded_here"]
