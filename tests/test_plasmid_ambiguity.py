"""The tiering of the plasmid negative set, and the five ways it could have lied.

WHY THESE TESTS. A tiering that cleans a negative set lowers the measured false-call rate
by construction, which is the shape of result that is usually a control unable to fail. So
these tests are about the machinery that decides whether a tier means anything: the words
coming from the declaration and not the script, the word-boundary match that stopped
`choline` from being a holin, the exclusions that stop a type VI secretion system from
being a virion, the three-hallmark floor between `ambiguous` and `likely viral`, and the
one that matters most - that geNomad's `virus_hallmark` flag on a DNA invertase cannot
reach the primary tiering, because that is the circularity this experiment nearly shipped.
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "experiments"))

import plasmid_ambiguity as pa  # noqa: E402
import plasmid_evidence as pe  # noqa: E402

DECL = json.loads((ROOT / "experiments" / "plasmid_ambiguity.json").read_text())


def item(channel, what="x", start=10, end=20, words=None):
    return {"channel": channel, "what": what, "start": start, "end": end,
            "words": words or []}


# ---------------------------------------- 1. the vocabulary lives in the declaration
def test_the_words_and_the_exclusions_come_from_the_declaration():
    w = DECL["the_hallmark_words"]
    assert "terminase" in w["virion_structural"]
    assert "secretion system" in w["the_structural_exclusions"]
    # The lysis words the declaration names as also labelling bacterial autolysins are
    # exactly the set the robustness variant drops. A script-side set that drifted from
    # the declared one would make the variant unreadable.
    assert pa.LYSIS_WORDS == {"holin", "endolysin", "spanin", "lysis"}
    for word in pa.LYSIS_WORDS:
        assert word in w["virion_structural"] or word in w["phage_nonstructural"]


# ---------------------------------------- 2. the word boundary, which caught four families
def test_the_hallmark_selection_matches_on_word_boundaries(tmp_path):
    import gzip
    models = [
        ("Choline_kinase", "PF01633.27", "Choline/ethanolamine kinase"),
        ("Tetraspanin", "PF00335.28", "Tetraspanin family"),
        ("Terminase_1", "PF03354.19", "Phage terminase large subunit"),
    ]
    src = tmp_path / "pfam.hmm.gz"
    with gzip.open(src, "wt") as fh:
        for name, acc, desc in models:
            fh.write(f"HMMER3/f\nNAME  {name}\nACC   {acc}\nDESC  {desc}\n//\n")
    sel = pe.select_hallmarks(src, DECL["the_hallmark_words"]["virion_structural"],
                              tmp_path / "out.hmm")
    # `choline` contains `holin` and `tetraspanin` contains `spanin`; a substring test
    # selected both and four real Pfam families like them before this was fixed.
    assert sel["accessions"] == ["PF03354.19"]
    assert sel["matched_words_by_family"]["Terminase_1"] == ["terminase"]


# ---------------------------------------- 3. the tier boundaries are where declared
def test_three_hallmarks_is_likely_viral_and_one_is_ambiguous():
    one = [item("pfam_hallmark", words=["terminase"])]
    tier, why = pa.tier_of(one, "Plasmid", False, 50_000)
    assert tier == "ambiguous" and why
    three = [item("pfam_hallmark", start=10, end=20, words=["terminase"]),
             item("ncbi_structural", start=30, end=40, words=["major capsid"]),
             item("genomad_virion_hallmark", start=50, end=60, words=["portal protein"])]
    assert pa.tier_of(three, "Plasmid", False, 50_000)[0] == "likely_viral"


def test_a_provirus_over_half_the_record_is_likely_viral_and_a_small_one_is_ambiguous():
    big = [item("genomad_provirus", start=1, end=30_000)]
    assert pa.tier_of(big, "Plasmid", False, 50_000)[0] == "likely_viral"
    small = [item("genomad_provirus", start=1, end=5_000)]
    assert pa.tier_of(small, "Plasmid", False, 50_000)[0] == "ambiguous"


def test_the_two_clean_strata_are_not_merged():
    assert pa.tier_of([], "Plasmid", False, 50_000)[0] == "clean_screened"
    assert pa.tier_of([], None, False, 50_000)[0] == "clean_unscreened"
    # Absence from the catalogue is absence of screening, not a negative result.
    assert pa.tier_of([], "P-P", False, 50_000)[0] == "ambiguous"
    assert pa.tier_of([], "Phage", False, 50_000)[0] == "likely_viral"
    assert pa.tier_of([], None, True, 50_000)[0] == "likely_viral"


# ---------------------------------------- 4. THE circularity test
def test_a_shared_mobile_gene_cannot_reach_the_primary_tiering():
    """geNomad's `virus_hallmark` on a DNA invertase must not make a record viral.

    81 of the 718 hallmark genes in this negative set carry the marker whose own
    description is "Site-specific DNA recombinase related to the DNA invertase Pin", which
    is the class results/plasmid_calls/ identifies the surviving calls as. If that reaches
    the primary tiering, the clean tier loses exactly the fragments hapax calls, for the
    same gene, and the clean-tier rate falls because the tiering assumed the answer.
    """
    shared = [item("genomad_shared_mobile_gene") for _ in range(5)]
    assert pa.tier_of(shared, "Plasmid", False, 50_000)[0] == "clean_screened"
    # It is counted in the declared variant, and only there.
    assert pa.tier_of(shared, "Plasmid", False, 50_000,
                      shared_genes_count=True)[0] == "ambiguous"
    assert "genomad_shared_mobile_gene" not in pa.STRUCTURAL_CHANNELS


# ---------------------------------------- 5. the variant drops only what it declares
def test_the_lysis_variant_drops_lysis_only_evidence_and_keeps_the_rest():
    lysis_only = item("pfam_hallmark", words=["holin"])
    mixed = item("ncbi_structural", words=["holin", "terminase"])
    plain = item("ncbi_structural", words=["major capsid"])
    kept = pa.without_lysis_words([lysis_only, mixed, plain])
    assert kept == [mixed, plain]
    # An item with no recorded word is never dropped: a provirus region carries no word
    # and losing it would silently change the tiering the variant is meant to probe.
    assert pa.without_lysis_words([{"channel": "genomad_provirus", "start": 1, "end": 9}])


# ---------------------------------------- 6. the committed result says what the report says
def test_the_committed_result_carries_its_declaration_and_a_clean_tree():
    res = ROOT / "results" / "plasmid_ambiguity" / "plasmid_ambiguity_s1.json"
    m = json.loads(res.read_text())
    assert m["declaration"]["path"] == "experiments/plasmid_ambiguity.json"
    assert m["provenance"]["tree_dirty"] is False
    c4 = m["controls"]["C4_the_reproduction_check"]
    assert c4["found_in_the_regenerated_draw"] == c4["published_survivors"] == 188
    assert c4["fragments_regenerated"] == 995
    assert sum(m["tier_census"].values()) == 995
    # The shuffled null, as an explicit census rather than an absent table.
    assert m["controls"]["C3_the_shuffled_null"]["proteins_with_a_hallmark"] == 0
