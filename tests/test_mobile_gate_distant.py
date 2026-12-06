"""Synthetic cases with answers known in advance, for the distant-gate experiment.

Each one is a defect that would be silent in the result: a tiling that keeps a short tail
would score a 400 nt fragment beside 1,500 nt ones at a different operating point of a
length-dependent tier; a family census that looked like a partition would have a reader add
23 refusals out of 13; a detection-loss count that missed the all-refused case would report
a lost genome as a fragment percentage.
"""

from __future__ import annotations

import json
import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "experiments"))

import mobile_gate_distant as mgd  # noqa: E402


def test_fragments_tile_from_zero_and_discard_the_remainder():
    # 3,200 nt gives two whole 1,500 nt tiles and a 200 nt tail that must NOT be emitted.
    seq = "ACGT" * 800
    frags = mgd.fragments(seq, width=1500)
    assert [len(f) for f in frags] == [1500, 1500]
    assert frags[0] == seq[:1500] and frags[1] == seq[1500:3000]
    # Exactly one width is one fragment; one base short is none, never a short one.
    assert len(mgd.fragments("A" * 1500, width=1500)) == 1
    assert mgd.fragments("A" * 1499, width=1500) == []


def test_parse_gb_reads_the_sequence_and_a_wrapped_translation():
    record = (
        "LOCUS       NC_000001            12 bp    DNA     linear   VRL\n"
        "VERSION     NC_000001.1\n"
        "FEATURES             Location/Qualifiers\n"
        "     CDS             1..12\n"
        '                     /product="hypothetical protein"\n'
        '                     /translation="MKV\n'
        '                     LLA"\n'
        "ORIGIN\n"
        "        1 acgtacgtac gt\n"
        "//\n"
    )
    out = mgd.parse_gb(record.splitlines(keepends=True))
    assert out["seq"] == "ACGTACGTACGT"
    assert out["proteins"] == ["MKVLLA"]
    assert out["products"] == ["hypothetical protein"]


def test_parse_gb_raises_on_a_truncated_translation():
    # A record cut mid-translation must stop the run: a short protein set would read as a
    # genome with fewer genes and would move the distance axis silently.
    bad = (
        "VERSION     NC_000002.1\n"
        '                     /translation="MKV\n'
    )
    with pytest.raises(SystemExit):
        mgd.parse_gb(bad.splitlines(keepends=True))


def test_parse_gb_raises_when_there_is_no_origin():
    with pytest.raises(SystemExit):
        mgd.parse_gb(["VERSION     NC_000003.1\n", "//\n"])


def test_genomes_of_strips_the_fragment_suffix():
    assert mgd.genomes_of(["NC_1.1|frag0007", "NC_1.1|frag0008", "NC_2.1"]) == {
        "NC_1.1", "NC_2.1"}


def test_phage_named_is_a_rule_over_the_organism_field():
    rows = [
        {"versioned_accession": "NC_1.1", "organism": "Escherichia phage ID21"},
        {"versioned_accession": "NC_2.1", "organism": "ssRNA phage LeviOr01"},
        {"versioned_accession": "NC_3.1", "organism": "Tomato mosaic virus"},
        {"versioned_accession": "NC_4.1", "organism": "Bacteriophage DSS3_VP1"},
    ]
    # Case-insensitive, and `Bacteriophage` contains `phage`, which is the intended reading:
    # the rule is a substring over a committed field and is declared as that.
    assert mgd.phage_named(rows) == ["NC_1.1", "NC_2.1", "NC_4.1"]


def _groups():
    return {"phage_named": {"panel_fragments": ["A|f1", "A|f2", "B|f1"]},
            "all_160": {"panel_fragments": ["A|f1", "A|f2", "B|f1", "C|f1"]}}


def test_detection_loss_counts_only_genomes_that_lost_every_call():
    kept = {"A|f1", "A|f2", "B|f1", "C|f1"}
    removed = {"A|f1", "B|f1"}          # A keeps one call; B loses its only one.
    out = mgd.detection_loss(kept, removed, _groups())
    assert out["phage_named"]["genomes_with_at_least_one_fragment_call"] == 2
    assert out["phage_named"]["genomes_whose_every_fragment_call_is_refused"] == 1
    assert out["phage_named"]["the_genomes"] == ["B"]
    # C is called and not refused, so the wider population gains a genome and no loss.
    assert out["all_160"]["genomes_with_at_least_one_fragment_call"] == 3
    assert out["all_160"]["the_genomes"] == ["B"]


def test_detection_loss_is_zero_when_nothing_is_removed():
    out = mgd.detection_loss({"A|f1", "B|f1"}, set(), _groups())
    assert out["phage_named"]["genomes_whose_every_fragment_call_is_refused"] == 0


def test_refusing_families_is_not_a_partition_and_says_so():
    detail = {
        "A|f1": {"families_that_fired": ["Phage_integrase", "rve"]},
        "B|f1": {"families_that_fired": ["Phage_integrase"]},
        "C|f1": {"families_that_fired": ["OrfB_IS605"]},
    }
    out = mgd.refusing_families(detail, _groups(), "panel_fragments")
    # Two refusals, three family counts: the sum exceeds the refusals by construction.
    assert out["refusals_by_family"] == {"Phage_integrase": 2, "rve": 1, "OrfB_IS605": 1}
    assert sum(out["refusals_by_family"].values()) > len(detail)
    assert "sum above the number of refusals" in out["not_a_partition"]
    # C is outside the phage arm, so its family must not appear in the phage column.
    assert out["refusals_by_family_on_the_phage_arm"] == {"Phage_integrase": 2, "rve": 1}


def test_the_declaration_is_readable_and_names_its_thresholds():
    d = mgd.declared()
    assert d["the_kill_conditions"]["K1_ship_blocking"]
    assert "1.69" in d["the_kill_conditions"]["K1_ship_blocking"]
    assert mgd.PRODUCTION_ARM == "S_mobile_strict_Hsubject"
    # id15 must stay out of the tier list: it reads nothing and would be a column of zeros
    # that looks like a measurement of the gate.
    assert "id15" not in mgd.TIERS


def test_the_committed_report_is_the_one_the_prose_quotes():
    """The headline numbers, asserted rather than assumed.

    CLAUDE.md: a figure is generated from committed files, and prose that drifts from its
    outputs is how this repo has had to withdraw claims. These are the numbers REPORT.md,
    results/README.md and SPEC 12.16 state.
    """
    r = json.loads((Path(__file__).resolve().parents[1]
                    / "results/mobile_gate_distant/report.json").read_text())
    frag = {t: r["tiers"][t]["units"]["panel_fragments"]["by_population"]["phage_named"]
            for t in mgd.TIERS}
    assert [frag[t]["percent_of_calls_removed"] for t in mgd.TIERS] == \
        [0.939, 0.927, 0.889, 0.795, 0.683]
    assert frag["id35"]["exchange_rate_points_per_percent_lost"] == 3.8
    assert frag["id25"]["exchange_rate_points_per_percent_lost"] == 4.42
    gen = {t: r["tiers"][t]["units"]["panel_genomes"]["by_population"]["phage_named"]
           for t in mgd.TIERS}
    assert all(gen[t]["gate_removes"] == 0 for t in mgd.TIERS)
    assert [r["tiers"][t]["units"]["panel_fragments"]
            ["C2_subjects_carrying_a_mobile_family"]["mobile_strict"]
            for t in mgd.TIERS] == [43, 39, 32, 24, 7]
    loss = r["tiers"]["id25"]["units"]["panel_fragments"]["detection_loss"]
    assert loss["phage_named"]["genomes_whose_every_fragment_call_is_refused"] == 0
    assert loss["all_160"]["the_genomes"] == ["NC_028256.1"]
    assert not any(v["fires"] for v in r["the_kill_conditions"].values())
    # The nulls, as an explicit census rather than an empty table.
    for t in mgd.TIERS:
        assert sum(v["shipped_route_calls"] for v in r["nulls"][t].values()) == 0
        assert sum(v["gate_removes"] for v in r["nulls"][t].values()) == 0
