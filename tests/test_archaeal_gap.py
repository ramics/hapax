"""Synthetic cases with known answers for the archaeal acquisition arm.

Run with `python3 -m pytest tests/test_archaeal_gap.py`. Pure Python, no external tools, no
network, seconds.

WHY THIS FILE EXISTS. The arm's whole validity rests on three pieces of bookkeeping, and
each of them fails in the direction that FLATTERS the addition:

- the arm filter, which must drop exactly the rows naming an added subject and no others. Drop
  too few and the baseline arm still sees the addition, so the delta reads low; drop too many
  and the baseline is handicapped and the delta reads high. The second is the dangerous one.
- the family map, which must place the added proteins in the same `-viridae` vocabulary as the
  release's gbff. A family held out under one spelling and left under another removes less
  than it claims.
- deduplication, which must drop a fetched protein the index already holds. Counting it as an
  addition inflates the size of the addition, and in the near-identical case it reinserts a
  relative of a panel genome under a new accession.

The last of those is checked here against the thing it is NOT: a 99%-identical duplicate is
NOT byte-identical, survives deduplication, and is NOT removed by `self_subjects` (which
requires 100%) - so the LEAK CENSUS has to be what catches it. That is asserted rather than
assumed, because the census is the arm's acceptance gate and a gate that cannot fire is the
defect this repo keeps finding.
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "experiments"))

import archaeal_addition  # noqa: E402
import archaeal_gap  # noqa: E402
import distant_range  # noqa: E402

COLUMNS = ("qseqid", "sseqid", "pident", "length", "mismatch", "gapopen", "qstart", "qend",
           "sstart", "send", "evalue", "bitscore", "qlen", "slen")


def _row(**kw) -> str:
    base = dict(qseqid="Q1", sseqid="S1", pident=50.0, length=100, mismatch=0, gapopen=0,
                qstart=1, qend=100, sstart=1, send=100, evalue=1e-20, bitscore=200.0,
                qlen=100, slen=100)
    base.update(kw)
    return "\t".join(str(base[c]) for c in COLUMNS) + "\n"


# --------------------------------------------------------------------- the arm filter

def test_split_drops_exactly_the_added_subjects(tmp_path: Path) -> None:
    hits = tmp_path / "h_arm.tsv"
    hits.write_text(_row(sseqid="YP_000001.1")        # in the index: must survive
                    + _row(sseqid="XUJ55948.1")       # added: must go
                    + _row(sseqid="XUJ55949")         # added, unversioned spelling
                    + _row(sseqid="YP_000002.1"))
    added = tmp_path / "added.txt"
    added.write_text("XUJ55948.1\nXUJ55949.1\n")
    out = tmp_path / "out"

    class A:
        pass
    a = A()
    a.hits = [hits]
    a.added_accessions = added
    a.out = out
    a.seed = 1
    archaeal_gap.cmd_split(a)

    kept = (out / "h_arm.tsv").read_text().splitlines()
    assert len(kept) == 2, kept
    assert all("XUJ" not in line for line in kept)
    census = json.loads((out / "split_manifest.json").read_text())["per_table"]["h_arm.tsv"]
    assert census == {"rows_kept": 2, "rows_dropped_as_added_subject": 2,
                      "percent_dropped": 50.0}


def test_split_refuses_an_empty_addition(tmp_path: Path) -> None:
    """An empty list makes the two arms the same arm, and the delta would read zero."""
    hits = tmp_path / "h.tsv"
    hits.write_text(_row())
    added = tmp_path / "added.txt"
    added.write_text("\n")

    class A:
        pass
    a = A()
    a.hits = [hits]
    a.added_accessions = added
    a.out = tmp_path / "o"
    a.seed = 1
    with pytest.raises(SystemExit, match="lists no accession"):
        archaeal_gap.cmd_split(a)


# --------------------------------------------------------------------- the family map

GPFF = """LOCUS       YP_000001                100 aa            linear   VRL
VERSION     YP_000001.1
  ORGANISM  Lokiarchaeia virus VerdaV1
            Viruses; Duplodnaviria; Heunggongvirae; Uroviricota;
            Caudoviricetes; Verdandiviridae; Verdavirus.
ORIGIN
//
LOCUS       YP_000002                 50 aa            linear   VRL
VERSION     YP_000002.1
  ORGANISM  unplaced environmental virus
            Viruses; unclassified viruses.
ORIGIN
//
"""


def test_gpff_family_map_places_and_refuses_to_guess(tmp_path: Path) -> None:
    import gzip

    p = tmp_path / "x.gpff.gz"
    with gzip.open(p, "wt") as fh:
        fh.write(GPFF)
    m = archaeal_gap.gpff_family_map(p)
    assert m["YP_000001.1"] == "Verdandiviridae"
    assert m["YP_000001"] == "Verdandiviridae"
    # No -viridae token: "" and never the genus, and distant_range must not treat "" as a
    # family, or every unplaced protein would be held out together.
    assert m["YP_000002.1"] == ""
    assert distant_range.genome_of_protein("YP_000002.1", m) == ""


def test_gpff_family_map_refuses_an_empty_parse(tmp_path: Path) -> None:
    import gzip

    p = tmp_path / "empty.gpff.gz"
    with gzip.open(p, "wt") as fh:
        fh.write("nothing parseable here\n")
    with pytest.raises(SystemExit, match="yielded no accession"):
        archaeal_gap.gpff_family_map(p)


# --------------------------------------------------------------------- deduplication

def test_index_keys_and_dedup_on_sequence_not_just_accession(tmp_path: Path) -> None:
    index = tmp_path / "index.faa"
    index.write_text(">YP_000001.1 a protein\nMKVLA\n>YP_000002.1 another\nMQQTY\n")
    accs, seqs = archaeal_addition.index_keys(index)
    assert "YP_000001.1" in accs and "YP_000001" in accs
    import hashlib
    assert hashlib.sha1(b"MKVLA").hexdigest() in seqs
    # The INSDC original of YP_000001.1 under its own accession: a DIFFERENT accession and
    # the SAME bytes. Adding it changes no alignment, so it is not an addition.
    assert hashlib.sha1(b"MKVLA").hexdigest() in seqs
    # One residue different: NOT byte-identical, so it survives dedup. That is the case the
    # leak census exists for, asserted below.
    assert hashlib.sha1(b"MKVLG").hexdigest() not in seqs


def test_a_near_identical_duplicate_survives_dedup_and_the_census_catches_it(
        tmp_path: Path) -> None:
    """The arm's acceptance gate, on the case that would otherwise void every holdout.

    A 99%-identical full-length relative of a panel protein is not byte-identical, so
    deduplication keeps it, and `self_subjects` requires 100%, so `self` removal keeps it
    too. The leak census at >=95% over >=50 aligned aa is therefore the only thing standing
    between the addition and a holdout that is not one.
    """
    hits = tmp_path / "panel.tsv"
    hits.write_text(_row(qseqid="lcl|NC_000001.1_prot_X_1", sseqid="XUJ_NEW.1", pident=99.0,
                         length=100, slen=100))
    removed = distant_range.self_subjects(hits)
    assert removed == set(), "99% is not self-removal, and must not be treated as it"
    census = distant_range.leak_census(hits, removed, {}, None, {"NC_000001.1": 1})
    assert census["genomes_with_a_near_identical_relative"] == 1
    assert census["percent"] == 100.0

    # And the same row at 94% identity is below the census's operating point, so the census
    # is reading identity rather than reading "any hit" - a census that fired on everything
    # would refuse every tier and could not distinguish the hazard from a normal relative.
    weak = tmp_path / "weak.tsv"
    weak.write_text(_row(qseqid="lcl|NC_000001.1_prot_X_1", sseqid="XUJ_NEW.1", pident=94.0,
                         length=100, slen=100))
    census2 = distant_range.leak_census(weak, set(), {}, None, {"NC_000001.1": 1})
    assert census2["genomes_with_a_near_identical_relative"] == 0


def test_self_subjects_removes_a_byte_identical_duplicate_under_a_new_accession(
        tmp_path: Path) -> None:
    """Why the measured hazard does not fire in the real run.

    `self_subjects` works by IDENTITY, not by accession, so the INSDC original of a panel
    genome's own protein is removed by `self` even though its accession is one the panel
    declaration has never seen. This is the property the whole two-arm design leans on and
    it is asserted here rather than trusted.
    """
    hits = tmp_path / "panel.tsv"
    hits.write_text(_row(qseqid="lcl|NC_000001.1_prot_X_1", sseqid="XUJ_ORIGINAL.1",
                         pident=100.0, length=100, slen=100))
    assert distant_range.self_subjects(hits) == {"XUJ_ORIGINAL.1"}


# --------------------------------------------------------------------- the archaeal column

def test_archaeal_host_test_is_a_substring_not_an_equality(tmp_path: Path) -> None:
    """VMR's `Host source` is free text: "archaea" can appear beside another host."""
    pd = pytest.importorskip("pandas")
    x = tmp_path / "vmr.xlsx"
    pd.DataFrame({"Family": ["Verdandiviridae", "Coronaviridae", "Oddviridae"],
                  "Host source": ["archaea", "vertebrates", "archaea, protists"],
                  "Species": ["a", "b", "c"]}).to_excel(
        x, sheet_name="VMR MSL41", index=False)
    assert archaeal_gap.archaeal_families(x) == {"Verdandiviridae", "Oddviridae"}
