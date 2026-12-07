"""Synthetic cases for the "all the RNA" grid, answers known in advance.

The cases that matter are the ones that would let a looser operating point look better than
it is: a band that silently drops short records, a witness turned off by accident rather
than by the declared axis, and a grid point read against a null measured somewhere else.
"""
from __future__ import annotations

import random
import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "experiments"))

import rna_all  # noqa: E402


def test_the_shipped_point_is_in_the_declared_grid():
    # If it were not, nothing in the run could be compared with what ships, and the
    # reproduction assertion would have no point to assert at.
    import plasmid_below_one as pbo
    assert pbo.OPERATING_BITSCORE in rna_all.BITSCORES
    assert 0.0 in rna_all.MARGINS
    assert "on" in rna_all.WITNESS and "off" in rna_all.WITNESS


def test_the_grid_only_ever_loosens():
    assert max(rna_all.BITSCORES) == 50.0
    assert max(rna_all.MARGINS) == 0.0


def test_the_band_census_counts_what_it_dropped():
    seqs = {"long": "A" * 1000, "short": "AC" * 10, "exact": "G" * 500}
    cut = rna_all.cut_band(seqs, 500, random.Random(1))
    assert cut["census"] == {"offered": 3, "cut": 2,
                             "skipped_shorter_than_the_band": 1, "width": 500}
    # A band that dropped a third of its records and reported a recall over the original
    # denominator would read as a loss of recall that is really a change of denominator.
    assert len(cut["seqs"]) == 2
    assert all(len(v) == 500 for v in cut["seqs"].values())


def test_the_band_is_reproducible_from_its_seed_and_moves_with_it():
    seqs = {"a": "".join(random.Random(7).choice("ACGT") for _ in range(4000))}
    one = rna_all.cut_band(seqs, 500, random.Random(1))["seqs"]
    again = rna_all.cut_band(seqs, 500, random.Random(1))["seqs"]
    other = rna_all.cut_band(seqs, 500, random.Random(2))["seqs"]
    assert one == again
    assert one != other


def test_the_band_names_carry_the_width_and_the_offset():
    cut = rna_all.cut_band({"rec": "A" * 900}, 500, random.Random(3))["seqs"]
    name = next(iter(cut))
    assert name.startswith("rec|b500|")
    assert int(name.rsplit("|", 1)[1]) + 500 <= 900


LAB = {"RNA_1": "rna", "DNA_1": "dna"}


def _hsp(q, s, bits, qs=1, qe=300, ss=1, se=100):
    return {"query": q, "subject": s, "bits": float(bits), "pident": 50.0, "aln": 100,
            "evalue": 1e-9, "qs": qs, "qe": qe, "ss": ss, "se": se, "qlen": 400,
            "slen": 200}


def test_a_looser_floor_admits_a_call_the_shipped_floor_refuses():
    viral = {"c1": [_hsp("c1", "RNA_1", 30)]}
    at50 = rna_all.grid_point(["c1"], viral, {}, {"x": []}, LAB, bits=50.0, margin=0.0,
                              witness="on", overlap=0.5)
    at25 = rna_all.grid_point(["c1"], viral, {}, {"x": []}, LAB, bits=25.0, margin=0.0,
                              witness="on", overlap=0.5)
    assert at50["in_scope"] == 0
    assert at25["in_scope"] == 1


def test_the_scope_gate_still_holds_at_the_loosest_point():
    # The whole affordability of the loosening rests on this: a DNA-virus subject must not
    # come back in just because the floor dropped.
    viral = {"c1": [_hsp("c1", "DNA_1", 30)]}
    p = rna_all.grid_point(["c1"], viral, {}, {"x": []}, LAB, bits=25.0, margin=0.0,
                           witness="on", overlap=0.5)
    assert p["called"] == 1
    assert p["in_scope"] == 0


def test_witness_off_is_the_declared_axis_and_changes_the_answer():
    # One contig, one viral row, and a subject with a better cellular explanation. The
    # witness refuses it; witness=off keeps it. If these two ever read the same, the axis
    # is not doing anything and the manifest would be claiming a grid it does not have.
    viral = {"c1": [_hsp("c1", "RNA_1", 100)]}
    subject_cellular = {"RNA_1": [_hsp("RNA_1", "SOME_CELL_PROT", 500, qs=1, qe=100)]}
    on = rna_all.grid_point(["c1"], viral, {}, subject_cellular, LAB, bits=50.0,
                            margin=0.0, witness="on", overlap=0.5)
    off = rna_all.grid_point(["c1"], viral, {}, subject_cellular, LAB, bits=50.0,
                             margin=0.0, witness="off", overlap=0.5)
    assert on["in_scope"] == 0
    assert off["in_scope"] == 1
    assert on["witness"] == "on" and off["witness"] == "off"


def test_the_point_records_its_own_operating_point():
    p = rna_all.grid_point([], {}, {}, {"x": []}, LAB, bits=35.0, margin=-25.0,
                           witness="off", overlap=0.5)
    assert (p["bits"], p["margin"], p["witness"]) == (35.0, -25.0, "off")


def test_a_fate_table_with_no_rows_is_refused(tmp_path):
    p = tmp_path / "fates.tsv"
    p.write_text("contig\tlength_nt\tfate\n")
    with pytest.raises(rna_all.Disagrees) as e:
        rna_all.read_fates(p)
    assert "the whole negative rests on this partition" in str(e.value)


def test_the_fate_table_is_read_by_column_name_not_position(tmp_path):
    p = tmp_path / "fates.tsv"
    p.write_text("fate\tcontig\nnamed cellular, ribosomal or taxonomic background\tc1\n")
    assert rna_all.read_fates(p) == {"c1": rna_all.CELLULAR_FATE}


def test_the_negative_partition_name_matches_the_committed_partition():
    # A typo here makes the negative read zero calls, which is indistinguishable from a
    # loose point with no false calls at all - the best-looking possible result.
    tsv = Path(__file__).resolve().parents[1] / "results/contig_fates/contig_fates_s1.tsv"
    if not tsv.exists():
        pytest.skip("contig_fates_s1.tsv is not committed in this tree")
    fates = set(rna_all.read_fates(tsv).values())
    assert rna_all.CELLULAR_FATE in fates


def test_the_evalue_axis_exists_and_starts_at_the_module_default():
    # Amendment 2. If the first entry were not the shipped value, no added point could be
    # compared with what ships.
    import region_contest as rc
    assert rna_all.EVALUES_POST_HOC[0] == rc.SIGNIFICANCE
    assert max(rna_all.EVALUES_POST_HOC) >= 1.0


def test_read_hsps_default_significance_is_unchanged_by_the_new_keyword(tmp_path):
    # The parameter was added to a SHARED module. Every existing caller passes nothing, so
    # the default has to behave exactly as the constant did.
    import region_contest as rc
    p = tmp_path / "hits.tsv"
    rows = [
        # qseqid sseqid pident length mismatch gapopen qstart qend sstart send evalue bits qlen slen
        "q1\ts1\t50.0\t100\t10\t0\t1\t300\t1\t100\t1e-9\t120.0\t400\t200",
        "q2\ts2\t50.0\t100\t10\t0\t1\t300\t1\t100\t1e-3\t40.0\t400\t200",
    ]
    p.write_text("\n".join(rows) + "\n")
    assert sorted(rc.read_hsps(p)) == ["q1"]
    assert sorted(rc.read_hsps(p, significance=rc.SIGNIFICANCE)) == ["q1"]
    assert sorted(rc.read_hsps(p, significance=1e-2)) == ["q1", "q2"]


def test_a_point_records_the_significance_it_was_read_at():
    # A number without its operating point is unreadable, and this is the operating point
    # amendment 2 exists because nobody was reporting.
    p = rna_all.grid_point([], {}, {}, {"x": []}, LAB, bits=50.0, margin=0.0,
                           witness="on", overlap=0.5, significance=1e-1)
    assert p["significance"] == 1e-1


def test_a_subject_absent_from_the_label_table_raises_instead_of_reading_as_not_rna():
    # The defect this check exists for: the label table was built from the tables read at
    # the SHIPPED significance, so a subject reachable only at a looser E-value was absent,
    # and an absent subject reads as not-RNA. The looser points therefore refused exactly
    # the calls they exist to admit, by an amount that depended on which other arms shared
    # the invocation - 343 in scope with four arms and 351 with eight, from identical hit
    # tables. It must raise, not default.
    viral = {"c1": [_hsp("c1", "NOT_IN_THE_TABLE", 100)]}
    with pytest.raises(rna_all.Disagrees) as e:
        rna_all.grid_point(["c1"], viral, {}, {"x": []}, LAB, bits=50.0, margin=0.0,
                           witness="on", overlap=0.5)
    assert "absent from the label table" in str(e.value)


def test_a_subject_in_the_table_but_unresolved_is_a_declared_class_and_does_not_raise():
    # The distinction the check above turns on: `unresolved` is a label, and the scope rule
    # treats it as not-RNA on purpose. Only a subject missing from the table is an error.
    viral = {"c1": [_hsp("c1", "U_1", 100)]}
    p = rna_all.grid_point(["c1"], viral, {}, {"x": []}, dict(LAB, U_1="unresolved"),
                           bits=50.0, margin=0.0, witness="on", overlap=0.5)
    assert p["called"] == 1 and p["in_scope"] == 0
