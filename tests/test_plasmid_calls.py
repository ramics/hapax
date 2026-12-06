"""The plasmid false-call arms, and the four ways this experiment could have lied.

WHY THESE TESTS. Every arm here either widens what may explain a region or asks the same
question of the reference, and all of them cut the rate hard - 18.89% to between 2.6% and
13.7%. That is the shape of result that is usually a control unable to fail. So these tests
are about the machinery that decides whether a cut is real: the declaration being the source
of the thresholds rather than the script, the near-exact floor actually filtering, the
comparator filters removing something in the direction they claim, the GenBank parser not
inventing or silently dropping proteins, and the holdout removing by SEQUENCE rather than by
accession, which is the one that would have turned a total leak into a headline.
"""
from __future__ import annotations

import gzip
import json
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "experiments"))

import comparators as cmp  # noqa: E402
import plasmid_calls as pc  # noqa: E402
import plasmid_proteins as pp  # noqa: E402


def h(bits, qs, qe, subject="s", pident=50.0, aln=None, ss=1, se=100):
    return {"subject": subject, "pident": pident,
            "aln": (qe - qs) // 3 if aln is None else aln,
            "evalue": 1e-50, "bits": float(bits), "qs": qs, "qe": qe, "ss": ss, "se": se}


# ------------------------------------------- 1. the thresholds come from the declaration
def test_every_threshold_is_read_from_the_declaration_not_the_script():
    d = pc.declaration()
    assert d["the_arms"]["C_dominance"]["production_point"]["f"] == 0.75
    assert d["the_arms"]["A_plasmid_competitor"]["production_point"] == {
        "comparator": "sprot_nonviral + plasmid_heldout", "overlap": 0.5, "margin_bits": 0}
    f = d["the_third_round_declared_after_the_second"][
        "F_plasmid_gene_in_a_viral_record"]["production_point"]
    assert (f["min_pident"], f["min_aln_aa"]) == (95.0, 50)
    # Arm D is declared with no production point, so the file cannot later be read as
    # having intended to ship a name test.
    assert "production_point" not in d["the_arms"]["D_mobile_element_name"]
    # The grid that prices arm A is declared with none either.
    grid = d["the_second_round_declared_after_the_first"]["A_margin_grid"]
    assert "production_point" not in grid
    assert 0 in grid["grid"]["margin_bits"]  # the consistency point with arm A itself


def test_the_mobile_element_vocabulary_is_the_declared_one():
    words = pc.mobile_words()
    for expected in ("transposase", "integrase", "relaxase", "invertase"):
        assert expected in words
    assert len(words) >= 5


def test_a_missing_declaration_raises_rather_than_defaulting(monkeypatch, tmp_path):
    monkeypatch.setattr(pc, "DECL", tmp_path / "nope.json")
    with pytest.raises(SystemExit, match="no declared arms"):
        pc.declaration()


# --------------------------------------------- 2. the near-exact floor actually filters
def test_the_near_exact_floor_drops_homologues_and_keeps_the_same_gene():
    subjects = {
        "same_gene": [h(300, 1, 300, pident=99.1, aln=120)],
        "homologue": [h(300, 1, 300, pident=41.0, aln=120)],
        "too_short": [h(300, 1, 300, pident=100.0, aln=22)],
    }
    near = pc.near_exact_only(subjects, min_pident=95.0, min_aln=50)
    assert set(near) == {"same_gene"}
    # The whole point of arm F is that it is strictly weaker than arm E. If the floor let
    # everything through, arm F's smaller cost would be arm E's cost under another name.
    assert len(near) < len(subjects)


# ------------------------------------------------- 3. the witness, and its fallback form
def test_the_fallback_can_only_keep_more_than_the_argmax():
    # Two surviving rows: the best-scoring one names a refusable subject, the second does
    # not. results/dna_gap/ measured that asking only about the argmax drops the contig
    # whole, and charged the whole bill to DNA.
    surv = {"c": [h(200, 1, 300, subject="refusable"), h(150, 400, 700, subject="clean")]}
    witness = {"refusable": [h(400, 1, 300, subject="cellular", ss=1, se=100)]}
    argmax, _ = pc.witness_kept(surv, witness, fallback=False, overlap=0.5, margin=0)
    fallback, _ = pc.witness_kept(surv, witness, fallback=True, overlap=0.5, margin=0)
    assert argmax == set()
    assert fallback == {"c"}
    assert argmax <= fallback


def test_a_witness_with_no_row_for_the_subject_keeps_the_call():
    surv = {"c": [h(200, 1, 300, subject="unknown_subject")]}
    kept, census = pc.witness_kept(surv, {}, fallback=True, overlap=0.5, margin=0)
    assert kept == {"c"}
    assert census["kept"] == 1


# ----------------------------------------------------------- 4. the leak census is a rate
def test_the_leak_census_counts_asked_and_not_rows():
    hits = {"a": [h(300, 1, 300, pident=99.0, aln=200)],
            "b": [h(300, 1, 300, pident=30.0, aln=200)]}
    lc = pc.leak_census(hits, ["a", "b", "c_with_no_hit"])
    assert lc["asked"] == 3
    assert lc["with_any_plasmid_hit"] == 2
    assert lc["near_exact"] == 1
    assert lc["near_exact_share_of_asked"] == pytest.approx(1 / 3)


# --------------------------------------------- 5. the comparator filters, in both forms
NODES = "10239\t|\t1\t|\tsuperkingdom\t|\n11320\t|\t10239\t|\tspecies\t|\n9606\t|\t1\t|\tspecies\t|\n"
FASTA = (">sp|A|A_HUMAN Abortive phage resistance protein OS=Homo sapiens OX=9606 PE=1 SV=1\n"
         "MKV\n"
         ">sp|B|B_MCFA Genome polyprotein OS=Mosquito cell fusing agent OX=11320 "
         "PE=1 SV=1\n"
         "MKW\n"
         ">sp|C|C_HUMAN Actin OS=Homo sapiens OX=9606 PE=1 SV=1\n"
         "MKY\n")


def _write(tmp_path):
    nodes = tmp_path / "nodes.dmp"
    nodes.write_text(NODES)
    gz = tmp_path / "sprot.fasta.gz"
    with gzip.open(gz, "wt") as fh:
        fh.write(FASTA)
    return nodes, gz


def test_the_two_filters_disagree_in_both_directions_and_the_census_says_so(tmp_path):
    nodes, gz = _write(tmp_path)
    by_name = cmp.build(gz, tmp_path / "name.fasta", how="name")
    by_tax = cmp.build(gz, tmp_path / "tax.fasta", how="taxonomy", nodes_dmp=nodes)
    # The name filter throws out a CELLULAR anti-phage protein and keeps a viral
    # polyprotein whose description names neither a virus nor a phage.
    assert by_name["kept"] == 2 and by_name["dropped"] == 1
    assert by_tax["kept"] == 2 and by_tax["dropped"] == 1
    dis = by_tax["disagreements_with_the_name_filter"]
    assert dis["name_calls_viral_taxonomy_calls_cellular"] == 1
    assert dis["name_calls_cellular_taxonomy_calls_viral"] == 1
    assert "Abortive phage" in (tmp_path / "tax.fasta").read_text()
    assert "Abortive phage" not in (tmp_path / "name.fasta").read_text()


def test_a_comparator_whose_filter_removes_nothing_raises(tmp_path):
    gz = tmp_path / "clean.fasta.gz"
    with gzip.open(gz, "wt") as fh:
        fh.write(">sp|C|C_HUMAN Actin OS=Homo sapiens OX=9606 PE=1 SV=1\nMKY\n")
    with pytest.raises(SystemExit, match="removed nothing"):
        cmp.build(gz, tmp_path / "out.fasta", how="name")


def test_the_taxonomy_filter_refuses_without_a_taxonomy(tmp_path):
    _, gz = _write(tmp_path)
    with pytest.raises(SystemExit):
        cmp.build(gz, tmp_path / "out.fasta", how="taxonomy", nodes_dmp=None)


# ------------------------------------------- 6. the plasmid protein builder and its holdout
GBFF = """LOCUS       NZ_TEST1    100 bp    DNA     circular CON 01-JAN-2020
VERSION     NZ_TEST1.1
FEATURES             Location/Qualifiers
     CDS             1..30
                     /product="IS6-like element IS26 family transposase"
                     /protein_id="WP_000001.1"
                     /translation="MKVLL"
     CDS             40..70
                     /product="hypothetical protein"
                     /protein_id="WP_000002.1"
                     /translation="MKWAAA"
//
LOCUS       NZ_TEST2    100 bp    DNA     circular CON 01-JAN-2020
VERSION     NZ_TEST2.1
FEATURES             Location/Qualifiers
     CDS             1..30
                     /product="IS6-like element IS26 family transposase"
                     /protein_id="WP_000003.1"
                     /translation="MKVLL"
     CDS             40..70
                     /product="ParA-like partition protein"
                     /protein_id="WP_000004.1"
                     /translation="MKYCCC"
//
"""


def _gbff(tmp_path):
    p = tmp_path / "plasmid.1.genomic.gbff.gz"
    with gzip.open(p, "wt") as fh:
        fh.write(GBFF)
    return p


def names_of(fa: Path) -> list[str]:
    return [l[1:].split()[0] for l in fa.read_text().splitlines() if l.startswith(">")]


def test_the_builder_deduplicates_by_sequence_and_censuses_what_it_dropped(tmp_path):
    gb = _gbff(tmp_path)
    out = tmp_path / "all.faa"
    census = {"cds_with_translation": 0, "duplicate_sequence": 0, "written": 0,
              "empty_translation": 0, "excluded_by_holdout": 0}
    seen: set[bytes] = set()
    with out.open("w") as fh:
        with gzip.open(gb, "rt") as src:
            pp.parse_gbff(src, fh, seen, census)
    assert census["cds_with_translation"] == 4
    # MKVLL appears in both records: the same protein twice is not a better comparator, and
    # DIAMOND's E-value divides by the database size it was built from.
    assert census["duplicate_sequence"] == 1
    assert census["written"] == 3
    assert names_of(out) == ["WP_000001.1", "WP_000002.1", "WP_000004.1"]


def test_only_records_emits_one_records_proteins(tmp_path):
    gb = _gbff(tmp_path)
    out = tmp_path / "one.faa"
    census = {"cds_with_translation": 0, "duplicate_sequence": 0, "written": 0,
              "empty_translation": 0, "excluded_by_holdout": 0}
    with out.open("w") as fh, gzip.open(gb, "rt") as src:
        pp.parse_gbff(src, fh, set(), census, only_records={"NZ_TEST2.1"})
    assert names_of(out) == ["WP_000003.1", "WP_000004.1"]


def test_the_holdout_removes_by_sequence_and_not_by_accession(tmp_path):
    """The test that stands between a total leak and a headline.

    The negatives are RefSeq plasmid records and 96.88% of them have a near-exact hit in the
    full index, so the held-out comparator is the production point. Exact deduplication means
    the identical protein can have been written under whichever record reached it first - so
    excluding record NZ_TEST2's proteins BY ACCESSION would leave its transposase in the
    index under WP_000001.1, and the arm would read as working while searching the negative's
    own gene.
    """
    gb = _gbff(tmp_path)
    sampled = tmp_path / "sampled.faa"
    census = {"cds_with_translation": 0, "duplicate_sequence": 0, "written": 0,
              "empty_translation": 0, "excluded_by_holdout": 0}
    with sampled.open("w") as fh, gzip.open(gb, "rt") as src:
        pp.parse_gbff(src, fh, set(), census, only_records={"NZ_TEST2.1"})

    heldout = tmp_path / "heldout.faa"
    exclude = set()
    import hashlib
    seq: list[str] = []
    for line in sampled.read_text().splitlines():
        if line.startswith(">"):
            if seq:
                exclude.add(hashlib.sha256("".join(seq).encode()).digest())
            seq = []
        else:
            seq.append(line)
    if seq:
        exclude.add(hashlib.sha256("".join(seq).encode()).digest())
    census2 = {"cds_with_translation": 0, "duplicate_sequence": 0, "written": 0,
               "empty_translation": 0, "excluded_by_holdout": 0}
    with heldout.open("w") as fh, gzip.open(gb, "rt") as src:
        pp.parse_gbff(src, fh, set(), census2, exclude=exclude)
    kept = names_of(heldout)
    # WP_000001.1 is NZ_TEST1's copy of the SAME residues as the held-out WP_000003.1, and
    # it must be gone.
    assert kept == ["WP_000002.1"]
    assert census2["excluded_by_holdout"] == 3


def test_an_empty_holdout_fasta_is_refused_by_the_cli(tmp_path, monkeypatch, capsys):
    gb = _gbff(tmp_path)
    empty = tmp_path / "empty.faa"
    empty.write_text("")
    argv = ["plasmid_proteins.py", "--gbff", str(gb), "--out", str(tmp_path / "o.faa"),
            "--census", str(tmp_path / "c.json"), "--exclude-fasta", str(empty)]
    monkeypatch.setattr(sys, "argv", argv)
    with pytest.raises(SystemExit, match="holds no sequence"):
        pp.main()


def test_a_release_with_no_translation_is_a_refusal_not_an_empty_comparator(tmp_path,
                                                                           monkeypatch):
    gb = tmp_path / "plasmid.9.genomic.gbff.gz"
    with gzip.open(gb, "wt") as fh:
        fh.write("LOCUS x\nVERSION NZ_X.1\nFEATURES\n     gene            1..30\n//\n")
    argv = ["plasmid_proteins.py", "--gbff", str(gb), "--out", str(tmp_path / "o.faa"),
            "--census", str(tmp_path / "c.json")]
    monkeypatch.setattr(sys, "argv", argv)
    with pytest.raises(SystemExit, match="no /translation"):
        pp.main()


# ------------------------------------------------- 7. the committed result says what it says
RESULT = ROOT / "results" / "plasmid_calls"


@pytest.mark.skipif(not (RESULT / "plasmid_calls_s1.json").exists(),
                    reason="the committed result is not in this checkout")
def test_the_committed_result_reproduces_the_published_column_and_carries_the_declaration():
    d = json.loads((RESULT / "plasmid_calls_s1.json").read_text())
    neg = d["arms"]["neg_plasmid_b1500"]
    assert neg["reproduces_published"]["got"] == [995, 377, 188]
    assert d["declaration"]["sha256"]
    # The shuffled twins must be flat. An arm that raises calls on dinucleotide-shuffled
    # sequence is reading composition.
    sh = d["arms"]["neg_plasmid_b1500_shuffled"]
    assert sh["contest_baseline_called"] == 0
    assert all(v["called_after"] in (0, None) for v in sh["arms"].values())
