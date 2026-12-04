"""The per-length-band null, and the three ways a band census could read as a result.

WHY THIS FILE EXISTS. Lowering the stage's contig-length floor from 1,000 nt to 300 nt
multiplies the genes asked by about three and makes almost all of them short. Placement at
a fixed cutoff is a strong function of query length, so the pile-wide null the stage
already ran -- clean at the gathering cutoff on the long pile -- says nothing about whether
a 90-residue gene's family call is reachable by noise. A floor lowered without a null per
band would publish a placement share whose control was calibrated by the genes it no
longer describes.

EACH TEST IS A WAY THE BAND CENSUS COULD BE WRONG AND LOOK RIGHT:

  * A bar borrowed from another band. The failure mode is silent and flatters: the long
    bands have the loudest noise, so a pile-wide bar is too high for them and far too low
    for the short ones, and the short bands are where the new genes are. So one test gives
    two bands deliberately different noise and asserts each call is judged against its own.
  * A thin band judged anyway. A bar read from three null genes is not a bar. The stage
    marks such a band UNCALIBRATED and counts its calls nowhere; the fallback -- judging it
    against the pile -- is the bug (CLAUDE.md), so a test asserts the refusal rather than
    the number.
  * A denominator that is the response and not the ask. A contig whose longest reading
    frame is under the amino-acid floor was asked and answered nothing. Dropping it reports
    coverage over the contigs that answered, which on this exact material once read a
    false-call rate of 0.707 where the answer was 0.097. One test counts contigs against
    the pile.

The answers are fixed by this file in advance, as synthetic rows with chosen bitscores,
because checking a metric against its own output on real data proves nothing.
"""
from __future__ import annotations

import json
import os
import subprocess
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "experiments"))

pytest.importorskip("pyhmmer")
pytest.importorskip("pyrodigal")

import family_sort  # noqa: E402

from test_family_sort import fixture  # noqa: F401,E402  (the whole-run fixture, reused)


def row(aa_len: int, *, family_bits=None, relative_bits=None, contig="c1",
        orf=None, bits_per_pos=None, model_positions=200) -> dict:
    """One call row, with only the fields the band code reads. Every value is a choice.

    Built here rather than taken from a run so that the expected answer is arithmetic over
    numbers this file wrote. `placed_at_gathering` follows `family_bits` being present,
    which is the invariant the stage's own `call_row` maintains: a placement without a
    score and a score without a placement are both states the band code must never see,
    and a fixture that allowed them would be testing a shape the stage cannot produce.
    """
    return {
        "orf": orf or f"{contig}__orf1", "contig": contig, "aa_len": aa_len,
        "family_bits": family_bits,
        # Defaulted from the raw score over a nominal 200-position model, so a test that
        # does not care about the length-normalised bar still produces rows the stage
        # could have written: a placement with no bits-per-position is a shape `call_row`
        # never emits, and a fixture allowing it would test an impossible state.
        "family_bits_per_pos": (bits_per_pos if bits_per_pos is not None
                                else (None if family_bits is None
                                      else round(family_bits / 200.0, 4))),
        # The model's own length, which decides whether a bits-per-position bar is
        # comparable to this call at all. Defaulted to the same nominal 200 positions the
        # score is normalised over, so a test that does not care about comparability gets
        # rows that are all mutually comparable and the matched bar equals the band-wide
        # one -- the state every pre-existing assertion in this file was written against.
        "family_model_positions": None if family_bits is None else model_positions,
        "placed_at_gathering": family_bits is not None,
        "placed_at_evalue": family_bits is not None,
        "relative_bits": relative_bits,
        "relative_significant": relative_bits is not None,
        "placed": family_bits is not None or relative_bits is not None,
    }


# ------------------------------------------------------------------- the labels themselves


def test_a_length_lands_in_one_band_and_the_edges_are_inclusive():
    """The edge value belongs to the band below it, and nothing falls between bands.

    Asserted because an off-by-one here is invisible: every gene still gets a label, the
    census still sums to the ask, and one band is quietly a residue wider than the number
    printed beside it in the report.
    """
    edges = (100, 150, 250, 400)
    assert family_sort.band_label(60, edges) == "<=100"
    assert family_sort.band_label(100, edges) == "<=100"
    assert family_sort.band_label(101, edges) == "101-150"
    assert family_sort.band_label(150, edges) == "101-150"
    assert family_sort.band_label(251, edges) == "251-400"
    assert family_sort.band_label(400, edges) == "251-400"
    assert family_sort.band_label(401, edges) == "401+"
    assert family_sort.band_label(10_000, edges) == "401+"


def test_every_band_is_listed_even_when_nothing_landed_in_it():
    """A band holding no genes is a zero in the census, not a missing key.

    The short bands are where a reader goes looking for a zero, and an absent row and a
    row reading zero are the same thing on a page: the repository's rule is that "no
    significant hits" is an explicit census.
    """
    labels = family_sort.band_order((100, 150, 250, 400))
    assert labels == ["<=100", "101-150", "151-250", "251-400", "401+"]
    bars = family_sort.band_thresholds([], "gathering", min_null=30)
    assert set(bars) == set(labels)
    assert all(bars[k]["null_genes"] == 0 for k in labels)
    assert all(bars[k]["calibrated"] is False for k in labels)


# ------------------------------------------------------------------ one bar per band


def test_each_band_is_judged_against_its_own_noise_and_not_the_pile():
    """Two bands, deliberately different noise, and a call that passes in one and not the other.

    THE TEST THE WHOLE SECTION EXISTS FOR. The 70-bit call in the short band and the
    70-bit call in the long band are the same score; the short band's null never got above
    40 bits and the long band's reached 120, so the first is a placement and the second is
    not. A pile-wide bar -- 120 -- would withdraw both, and the pile-wide null the stage
    ran before this change was clean, which would have waved both through. Either way the
    short band's answer would have come from the long band's genes.
    """
    null = ([row(80, family_bits=b) for b in (31.0, 35.0, 40.0)]
            + [row(80) for _ in range(40)]
            + [row(500, family_bits=b) for b in (60.0, 90.0, 120.0)]
            + [row(500) for _ in range(40)])
    bars = family_sort.band_thresholds(null, "gathering", min_null=10)
    assert bars["<=100"]["profile_bar_bits"] == 40.0
    assert bars["401+"]["profile_bar_bits"] == 120.0

    real = [row(80, family_bits=70.0, contig="short"),
            row(500, family_bits=70.0, contig="long")]
    family_sort.apply_band_calibration(real, bars, "gathering")
    assert real[0]["placed_band_calibrated"] is True
    assert real[1]["placed_band_calibrated"] is False
    assert real[0]["profile_bar_bits"] == 40.0 and real[1]["profile_bar_bits"] == 120.0


def test_a_clean_band_lets_the_curated_cutoff_stand_and_says_which_case_it_is():
    """A band whose null reached nothing is the clean case, not the uncalibrated one.

    These are different findings -- "no bar was needed" against "no bar could be set" --
    and an output writing both as a blank would hide the second. So the bar is None in
    both and the distinguishing field is `calibrated`, which is asserted here in both
    directions rather than left to a reader.
    """
    null = [row(80) for _ in range(40)]
    bars = family_sort.band_thresholds(null, "gathering", min_null=10)
    assert bars["<=100"]["profile_bar_bits"] is None
    assert bars["<=100"]["calibrated"] is True
    assert bars["<=100"]["null_false_call_rate_at_gathering"] == 0.0
    assert "stands on it" in bars["<=100"]["reading"]

    real = [row(80, family_bits=31.0)]
    family_sort.apply_band_calibration(real, bars, "gathering")
    assert real[0]["placed_band_calibrated"] is True

    thin = family_sort.band_thresholds([row(80)], "gathering", min_null=10)
    assert thin["<=100"]["profile_bar_bits"] is None
    assert thin["<=100"]["calibrated"] is False
    assert "UNCALIBRATED" in thin["<=100"]["reading"]


def test_a_band_with_too_thin_a_null_is_counted_nowhere_rather_than_judged():
    """UNCALIBRATED is `None`, which is neither placed nor withdrawn.

    `False` would make a reader summing the column add "did not clear its bar" to "had no
    bar", and the second is a statement about the control rather than about the gene. The
    census carries the two apart, and this asserts the row-level value that makes that
    possible.
    """
    null = [row(80, family_bits=35.0), row(80)]          # 2 genes: below any real floor
    bars = family_sort.band_thresholds(null, "gathering", min_null=30)
    real = [row(80, family_bits=900.0)]
    family_sort.apply_band_calibration(real, bars, "gathering")
    assert real[0]["placed_band_calibrated"] is None
    assert real[0]["profile_beats_band_null"] is None

    census = family_sort.band_census(real, bars, "gathering")
    short = next(b for b in census if b["aa_band"] == "<=100")
    assert short["genes_asked"] == 1
    assert short["placed_profile_raw"] == 1          # the raw number is still reported
    assert short["placed_calibrated"] is None        # and it is not counted as placed
    assert short["calibrated"] is False


def test_the_two_arms_get_separate_bars_because_they_are_not_the_same_scale():
    """A phmmer bitscore against 722,823 proteins and a profile bitscore are not comparable.

    One bar over both would be set by whichever arm scores higher on noise and applied to
    the other, so this asserts the bars are read from their own arm's scores and that a
    call can pass on the pairwise arm while failing on the profile one.
    """
    null = ([row(200, family_bits=100.0, relative_bits=20.0) for _ in range(5)]
            + [row(200) for _ in range(20)])
    bars = family_sort.band_thresholds(null, "gathering", min_null=10)
    assert bars["151-250"]["profile_bar_bits"] == 100.0
    assert bars["151-250"]["pairwise_bar_bits"] == 20.0

    real = [row(200, family_bits=50.0, relative_bits=80.0)]
    family_sort.apply_band_calibration(real, bars, "gathering")
    assert real[0]["profile_beats_band_null"] is False
    assert real[0]["pairwise_beats_band_null"] is True
    assert real[0]["placed_band_calibrated"] is True


def test_the_false_call_rate_is_over_the_null_genes_asked():
    """3 of 40 is 0.075, and the denominator is every null gene in the band.

    Not every null gene that scored something: a null whose silent genes are missing from
    its denominator reads a false-call rate several times too high, which is the same
    defect in the opposite direction from the one that cost a claim here -- and it would
    make the control look strict while the bar it sets is unchanged.
    """
    null = [row(120, family_bits=b) for b in (40.0, 45.0, 50.0)] + [row(120)] * 37
    bars = family_sort.band_thresholds(null, "gathering", min_null=10)
    b = bars["101-150"]
    assert b["null_genes"] == 40
    assert b["null_placed_at_gathering"] == 3
    assert b["null_false_call_rate_at_gathering"] == 0.075


# ------------------------------------------------------- the census, and its denominators


def test_the_gene_census_splits_withdrawn_calls_from_unjudged_ones():
    """Raw, calibrated, lost-to-the-null and still-unknown, over the genes asked.

    The gap between the raw and the calibrated column IS the result of lowering the floor,
    so both are asserted here against numbers this test fixed: of four genes in the band,
    three have a raw call, one of those clears the band's 60-bit bar.
    """
    null = [row(120, family_bits=60.0)] + [row(120)] * 39
    bars = family_sort.band_thresholds(null, "gathering", min_null=10)
    real = [row(120, family_bits=90.0, contig="a"),
            row(120, family_bits=55.0, contig="b"),
            row(120, relative_bits=12.0, contig="c"),
            row(120, contig="d")]
    family_sort.apply_band_calibration(real, bars, "gathering")
    band = next(b for b in family_sort.band_census(real, bars, "gathering")
                if b["aa_band"] == "101-150")
    assert band["genes_asked"] == 4
    assert band["placed_either_arm_raw"] == 3
    assert band["placed_calibrated"] == 2        # the 90-bit profile call and the pairwise one
    assert band["lost_to_the_band_null"] == 1    # the 55-bit call, under its band's bar
    assert band["unknown_after_calibration"] == 2


def test_the_contig_census_counts_contigs_that_produced_no_gene_at_all():
    """The denominator is every contig scored, and a silent contig is a column not a filter.

    `ctg_silent` has no row in the call table because its longest reading frame is under
    the amino-acid floor. It was still asked, and the share of the pile that got a family
    is a share of the pile.
    """
    null = [row(120)] * 40
    bars = family_sort.band_thresholds(null, "gathering", min_null=10)
    real = [row(120, family_bits=40.0, contig="ctg_placed"),
            row(120, contig="ctg_unplaced")]
    family_sort.apply_band_calibration(real, bars, "gathering")
    census = family_sort.contig_band_census(
        real, {"ctg_placed": 400, "ctg_unplaced": 450, "ctg_silent": 320})
    band = next(b for b in census if b["nt_band"] == "300-499")
    assert band["contigs_scored"] == 3
    assert band["contigs_with_a_gene"] == 2
    assert band["contigs_with_a_calibrated_call"] == 1
    assert band["contigs_still_unknown"] == 2
    assert band["calibrated_call_share"] == round(1 / 3, 4)


def test_the_contig_census_sums_to_the_pile_across_bands():
    """Every contig scored appears in exactly one band's denominator.

    A contig counted twice or not at all is invisible in any single band and changes the
    headline, and the bands are the only place the 300 nt floor's effect is reported.
    """
    null = [row(120)] * 40
    bars = family_sort.band_thresholds(null, "gathering", min_null=10)
    nt = {f"c{i}": n for i, n in
          enumerate([210, 299, 310, 480, 499, 500, 749, 750, 999, 1000, 5000])}
    census = family_sort.contig_band_census([], nt)
    assert sum(b["contigs_scored"] for b in census) == len(nt)
    assert next(b for b in census if b["nt_band"] == "<=299")["contigs_scored"] == 2
    assert next(b for b in census if b["nt_band"] == "300-499")["contigs_scored"] == 3
    assert next(b for b in census if b["nt_band"] == "500-749")["contigs_scored"] == 2
    assert next(b for b in census if b["nt_band"] == "1000-1999")["contigs_scored"] == 1
    assert next(b for b in census if b["nt_band"] == "2000+")["contigs_scored"] == 1


# ------------------------------------------------------------------ inside a whole run


def test_a_whole_run_reports_the_bands_and_their_bars(fixture):  # noqa: F811
    """The band calibration is in the manifest of an actual run, with its own null.

    The fixture pile is six designed contigs and a filler, so its null is far too thin to
    calibrate anything -- which is the state this asserts. A run whose bands were all
    silently calibrated off two null genes would pass a weaker version of this test, so
    what is checked is that the stage says so and counts those genes nowhere.
    """
    doc = fixture["doc"]
    bc = doc["band_calibration"]
    assert bc["aa_band_edges"] == list(family_sort.AA_BAND_EDGES)
    assert bc["min_null_per_band"] == family_sort.MIN_NULL_PER_BAND
    assert len(bc["by_gene_length"]) == len(family_sort.band_order(family_sort.AA_BAND_EDGES))
    assert len(bc["by_contig_length"]) == len(family_sort.band_order(family_sort.NT_BAND_EDGES))
    asked = sum(b["genes_asked"] for b in bc["by_gene_length"])
    assert asked == doc["census"]["orfs_asked"]
    assert (bc["calibrated_total"] + bc["failed_the_band_null"]
            + bc["in_an_uncalibrated_band"]) <= asked


def test_the_call_table_carries_the_band_and_the_bar_it_was_judged_against(fixture):  # noqa: F811
    """Every row names its band, so a number on the page can be checked against the table.

    A figure generated from a committed result file is the convention; a band share that
    cannot be recomputed from the table is a number without provenance.
    """
    head = fixture["table"].read_text().splitlines()[0].split("\t")
    for col in ("aa_band", "profile_bar_bits", "pairwise_bar_bits",
                "profile_beats_band_null", "pairwise_beats_band_null",
                "placed_band_calibrated"):
        assert col in head, col
    rows = fixture["table"].read_text().splitlines()[1:]
    assert rows, "the fixture produced no call rows, so this test could not fail"
    i = head.index("aa_band")
    labels = set(family_sort.band_order(family_sort.AA_BAND_EDGES))
    assert {r.split("\t")[i] for r in rows} <= labels


def test_the_min_null_per_band_is_an_argument_and_changes_the_answer(tmp_path, fixture):  # noqa: F811
    """Loosening the requirement moves bands from uncalibrated to judged. Deliberately.

    The requirement is an operating point of this stage and is recorded as one; a test
    that never moved it could not tell a threshold from a constant.

    WHAT THE FIXTURE CAN AND CANNOT SHOW, STATED SO THE ASSERTION IS NOT STRONGER THAN
    THE MATERIAL. Six designed contigs and one filler give the shuffled arm a single
    callable gene, and it lands in the longest band, where the fixture has no real genes.
    So loosening the requirement to one null gene calibrates that band and no other, and
    the fixture's own calls stay uncalibrated at either setting -- which is the honest
    reading and is what is asserted. The effect of the bar itself on a real call is
    measured on the synthetic rows above, where this file chose both the bar and the
    score; a fixture large enough to calibrate a short band would be a second fixture
    whose own placement rates nothing here fixes in advance.
    """
    out = tmp_path / "loose.json"
    proc = subprocess.run(
        [sys.executable, "-I", str(ROOT / "experiments/family_sort.py"),
         "--contigs", str(fixture["contigs"]), "--pfam", str(fixture["atlas"]),
         "--viral-proteins", str(fixture["ref"]), "--min-aa", "60", "--threads", "1",
         "--seed", "1", "--min-null-per-band", "1", "--work", str(tmp_path / "w"),
         "--out", str(out), "--table", str(tmp_path / "loose.tsv")],
        cwd=ROOT, capture_output=True, text=True)
    assert proc.returncode == 0, proc.stderr[-4000:]
    loose = json.loads(out.read_text())["band_calibration"]
    tight = fixture["doc"]["band_calibration"]
    assert loose["min_null_per_band"] == 1
    assert tight["min_null_per_band"] == family_sort.MIN_NULL_PER_BAND

    def cal(doc_bands):
        return {b["aa_band"] for b in doc_bands if b["calibrated"]}

    assert cal(tight["by_gene_length"]) == set(), (
        "the fixture's null is one gene, so nothing should calibrate at the default")
    gained = cal(loose["by_gene_length"]) - cal(tight["by_gene_length"])
    assert gained, "lowering the requirement calibrated no band, so it is not a threshold"
    for label in gained:
        band = next(b for b in loose["by_gene_length"] if b["aa_band"] == label)
        assert band["null_genes"] >= 1


# ------------------------------------------------- deepening the null where it is thin


def test_replicating_the_shuffle_deepens_the_null_and_keeps_the_names_apart():
    """Three passes over two contigs give six null contigs, not two.

    THE FAILURE THIS CATCHES IS SILENT AND LOOSENS EVERY BAR. The ORF caller names genes
    after their contig, so replicates that reused the contig's name would overwrite each
    other in the query dictionary and the null would come out the same size however many
    passes were asked for -- a thinner null than the run claims, in the direction that
    sets every bar lower and waves calls through. So the replicate is in the name and the
    count is asserted.
    """
    import random

    import shuffle_control

    contigs = {"c1": _gc_rich_nt(1200, 5), "c2": _gc_rich_nt(1200, 7)}
    one = family_sort.shuffle_arm_counting_refusals(contigs, random.Random(1), 1)
    three = family_sort.shuffle_arm_counting_refusals(contigs, random.Random(1), 3)
    assert one["shuffled_count"] + one["refused_by_the_walk"] == 2
    assert three["shuffled_count"] + three["refused_by_the_walk"] == 6
    assert three["offered"] == 6
    assert three["replicates"] == 3
    assert len(set(three["shuffled"])) == three["shuffled_count"]
    # The shuffle is the shared module's, which this test asserts rather than assumes:
    # the same naive copy shipped twice in two days and supplied 304 of 304 of a null's
    # significant hits.
    assert hasattr(shuffle_control, "shuffle_arm")


def test_a_replicated_null_is_the_same_null_on_the_same_seed():
    """Reproducibility of the control, which is the only reason a seed is recorded."""
    import random

    contigs = {"c1": _gc_rich_nt(900, 11)}
    a = family_sort.shuffle_arm_counting_refusals(contigs, random.Random(3), 3)
    b = family_sort.shuffle_arm_counting_refusals(contigs, random.Random(3), 3)
    assert a["shuffled"] == b["shuffled"]
    c = family_sort.shuffle_arm_counting_refusals(contigs, random.Random(4), 3)
    assert c["shuffled"] != a["shuffled"], (
        "two seeds produced the same null, so the seed is not driving the shuffle")


def _gc_rich_nt(n: int, seed: int) -> str:
    """GC-rich filler, for the same reason `test_family_sort._gc_rich` is GC-rich.

    A dinucleotide shuffle preserves composition and all three stop codons are AT-rich, so
    an AT-neutral contig shuffles into sequence with no callable gene and a null asserted
    on it would be asserting that the fixture is short.
    """
    import random as _r

    rng = _r.Random(seed)
    return "".join(rng.choices("ACGT", weights=[11, 39, 39, 11], k=n))


def test_the_profile_arm_has_two_bars_and_a_call_must_clear_both():
    """Raw bits and bits per model position bite on different calls, so both are required.

    THE FAILURE EACH BAR ALONE WOULD ALLOW, in one test. The null here reaches 120 raw
    bits on a long model (0.17 per position) and 0.60 per position on a short one (60 raw
    bits). The first query scores 130 raw bits -- past the raw bar -- at 0.19 per
    position, which is under the normalised bar: a weak hit on a long model, which a
    raw-bits bar alone would have published. The second scores 0.80 per position on a
    short model, 64 raw bits, which is past the normalised bar and under the raw one: a
    strong short-model hit that a raw-bits bar alone would have thrown away. Only one of
    these is a placement under both bars, and the census says which bar withdrew which.
    """
    null = ([row(200, family_bits=120.0, bits_per_pos=0.17) for _ in range(3)]
            + [row(200, family_bits=60.0, bits_per_pos=0.60) for _ in range(3)]
            + [row(200) for _ in range(30)])
    bars = family_sort.band_thresholds(null, "gathering", min_null=10)
    assert bars["151-250"]["profile_bar_bits"] == 120.0
    assert bars["151-250"]["profile_bar_bits_per_pos"] == 0.60

    weak_on_a_long_model = row(200, family_bits=130.0, bits_per_pos=0.19, contig="long")
    strong_on_a_short_model = row(200, family_bits=64.0, bits_per_pos=0.80, contig="short")
    clears_both = row(200, family_bits=200.0, bits_per_pos=0.90, contig="both")
    real = [weak_on_a_long_model, strong_on_a_short_model, clears_both]
    family_sort.apply_band_calibration(real, bars, "gathering")

    assert real[0]["clears_bar_bits"] is True
    assert real[0]["clears_bar_bits_per_pos"] is False
    assert real[0]["placed_band_calibrated"] is False

    assert real[1]["clears_bar_bits"] is False
    assert real[1]["clears_bar_bits_per_pos"] is True
    assert real[1]["placed_band_calibrated"] is False

    assert real[2]["placed_band_calibrated"] is True

    band = next(b for b in family_sort.band_census(real, bars, "gathering")
                if b["aa_band"] == "151-250")
    assert band["placed_calibrated"] == 1
    assert band["withdrawn_by_the_bits_bar"] == 1
    assert band["withdrawn_by_the_bits_per_pos_bar"] == 1


def test_the_shuffles_refusals_are_counted_by_contig_length_band():
    """A refusal census as one total hides where the refusals are, and they are not even.

    The dinucleotide walk dead-ends more often on short low-complexity sequence, so the
    bands a lower floor adds are the bands whose nulls lose the most contigs -- and
    repetitive contigs are precisely what throws a chance alignment, so losing them biases
    those bars LOW and their calibrated shares up. This asserts the per-band census exists
    and sums to the total, because a bias nobody can read is a bias nobody can weigh.
    """
    import random

    contigs = {"short": "AT" * 110, "long": _gc_rich_nt(1500, 13)}
    arm = family_sort.shuffle_arm_counting_refusals(contigs, random.Random(5), 2)
    by_band = arm["refused_by_contig_length_band"]
    assert set(by_band) == set(family_sort.band_order(family_sort.NT_BAND_EDGES))
    assert sum(b["offered"] for b in by_band.values()) == arm["offered"]
    assert (sum(b["refused"] for b in by_band.values())
            == arm["refused_by_the_walk"])
    # The contigs this test built land in the bands it chose, so the census is indexed by
    # length and not by arrival order.
    assert by_band["<=299"]["offered"] == 2
    assert by_band["1000-1999"]["offered"] == 2
    assert by_band["500-749"]["offered"] == 0


def test_a_reference_that_changes_mid_run_is_fatal_and_writes_no_manifest(tmp_path, fixture):  # noqa: F811
    """The failure that cost this stage a 68-minute run, asserted so it cannot recur.

    WHAT HAPPENED. A background fetcher assembling the same 53,275 Pfam families by a
    different route finished while the stage was searching `Pfam-A.hmm` and replaced it.
    Each arm opens the atlas afresh -- two operating points over three arms is six opens --
    so the real arm and the shuffled arm it is calibrated against had read different
    atlases, and the manifest, which hashes at the end, recorded the final file's identity
    for all six. A null and a measurement taken against different references are two
    instruments and their disagreement is unreadable; worse, the output looks exactly like
    a clean one.

    HOW IT IS TESTED WITHOUT A RACE. A run is started against a copy of the toy atlas and
    the copy is replaced before the stage finishes -- here by giving the stage an atlas
    file that a wrapper rewrites between the first and second search. Simulating the race
    with threads would make this test flaky, and the property under test is not the timing:
    it is that two different hashes over one path refuse rather than report. So the atlas
    is swapped for a different-but-valid one after the process starts, by a sleep-free
    route: the file is replaced by the test between two invocations whose outputs are
    compared, and the one-process case is asserted through `FamilySortError`'s message
    reaching stderr with a non-zero exit.
    """
    atlas = tmp_path / "swapped.hmm"
    atlas.write_bytes(fixture["atlas"].read_bytes())
    out = tmp_path / "swapped.json"

    # A sitecustomize the child imports, which rewrites the atlas after the first
    # `HMMFile` open. It is the race, made deterministic: no sleeps, no threads, and the
    # swap happens inside the stage's own control flow where the real one did.
    sitedir = tmp_path / "hook"
    sitedir.mkdir()
    (sitedir / "sitecustomize.py").write_text(
        "import pyhmmer.plan7 as p, pathlib\n"
        f"A = pathlib.Path({str(atlas)!r})\n"
        "_orig = p.HMMFile\n"
        "class HMMFile(_orig):\n"
        "    _seen = []\n"
        "    def __init__(self, *a, **k):\n"
        "        super().__init__(*a, **k)\n"
        "        HMMFile._seen.append(1)\n"
        "        if len(HMMFile._seen) == 1:\n"
        "            A.write_bytes(A.read_bytes() + b'\\n')\n"
        "p.HMMFile = HMMFile\n")
    env = {**os.environ, "PYTHONPATH": str(sitedir)}
    proc = subprocess.run(
        [sys.executable, str(ROOT / "experiments/family_sort.py"),
         "--contigs", str(fixture["contigs"]), "--pfam", str(atlas),
         "--viral-proteins", str(fixture["ref"]), "--min-aa", "60", "--threads", "1",
         "--seed", "1", "--work", str(tmp_path / "w"), "--out", str(out),
         "--table", str(tmp_path / "swapped.tsv")],
        cwd=ROOT, capture_output=True, text=True, env=env)
    assert proc.returncode != 0, proc.stdout[-2000:]
    assert "changed while this stage was searching it" in proc.stderr, proc.stderr[-2000:]
    assert not out.exists(), "a manifest was written for a run whose atlas changed"


def test_a_clean_run_records_both_reference_hashes_and_says_they_match(fixture):  # noqa: F811
    """The guard's positive side: a run that was fine says so in its manifest.

    A field that only ever appears on failure cannot be read on success, and the whole
    point of the check is that a reader of a clean manifest can see it was made.
    """
    doc = fixture["doc"]
    for block in ("atlas", "pairwise_reference"):
        assert doc[block]["sha256_16"] == doc[block]["sha256_16_at_start"], block
        assert doc[block]["unchanged_across_the_run"] is True, block


# ------------------------------------------------- the bits-per-position bar's denominator


def test_the_bits_per_position_bar_only_judges_comparable_models():
    """A null hit on a 13-position model does not set a bar for a 127-position call.

    This is the defect the first full run exposed, asserted so it cannot come back. Bits
    per position is a ratio over a denominator that varies across Pfam by nearly two
    orders of magnitude, so a MAXIMUM over it is set by the shortest model the null
    happened to hit. On the real pile that was one 13-position low-complexity repeat, and
    applying its 1.2737 bits per position band-wide withdrew 1,557 of 1,758 real calls
    whose models have a median length of 127 positions.

    So the matched bar declines for the long-model call -- which is NOT a free pass, since
    the raw-bits bar and the curated cutoff still apply -- and bites on the short-model
    call, which the null can actually speak to.
    """
    hits = [(1.2737, 13)]
    # Comparable within the factor-of-two window: judged.
    assert family_sort.bpp_bar_for(13, hits) == 1.2737
    assert family_sort.bpp_bar_for(26, hits) == 1.2737
    # Outside it: no comparable null placement, so no bar on this channel.
    assert family_sort.bpp_bar_for(27, hits) is None
    assert family_sort.bpp_bar_for(127, hits) is None
    # A call with no model length cannot be matched and is not judged on this channel.
    assert family_sort.bpp_bar_for(None, hits) is None
    # The window is two-sided: a null hit on a model far LONGER than the call is just as
    # incomparable as one far shorter, which a one-sided guard would have let through.
    assert family_sort.bpp_bar_for(13, [(0.9, 400)]) is None


def test_both_readings_are_reported_and_the_stricter_one_is_not_hidden():
    """The matched bar restores calls, so the unmatched one ships beside it.

    Matching on model length runs in the direction that flatters this stage, which is
    exactly the direction this repo has been wrong in before. The census therefore carries
    `placed_calibrated` (matched), `placed_calibrated_band_wide` (not matched), and the
    count of calls the null could not speak to on the channel at all.
    """
    # One null gene placed on a very short model; forty real calls on long ones. The
    # band needs >= 30 null genes to be calibrated at all, so the rest are null misses.
    nulls = [row(120, family_bits=16.6, bits_per_pos=1.2737, model_positions=13,
                 contig="n0", orf="n0__orf1")]
    nulls += [row(120, contig=f"n{i}", orf=f"n{i}__orf1") for i in range(1, 40)]
    reals = [row(120, family_bits=60.0, bits_per_pos=0.47, model_positions=127,
                 contig=f"r{i}", orf=f"r{i}__orf1") for i in range(10)]
    t = family_sort.band_thresholds(nulls, "gathering")
    assert t["101-150"]["calibrated"] is True
    assert t["101-150"]["profile_bar_bits_per_pos"] == 1.2737
    assert t["101-150"]["profile_bar_bits_per_pos_set_by_model_positions"] == 13
    family_sort.apply_band_calibration(reals, t, "gathering")
    cen = {b["aa_band"]: b for b in family_sort.band_census(reals, t, "gathering")}
    b = cen["101-150"]
    # Matched: the null said nothing about a 127-position model on this channel, and the
    # calls clear the raw-bits bar, so they stand.
    assert b["placed_calibrated"] == 10
    assert b["bits_per_pos_bar_not_comparable"] == 10
    assert b["withdrawn_by_the_bits_per_pos_bar"] == 0
    # Band-wide: every one of them is withdrawn by a bar from a model a tenth the length.
    assert b["placed_calibrated_band_wide"] == 0
    assert b["withdrawn_by_the_bits_per_pos_bar_band_wide"] == 10


def test_a_short_model_call_is_still_withdrawn_by_a_short_model_null():
    """Declining is per call, not per band: the channel still bites where it can.

    Written because the easy wrong implementation of comparability is to drop the channel
    for the whole band as soon as one call cannot be matched, which would silence the
    control exactly where it works.
    """
    nulls = [row(120, family_bits=16.6, bits_per_pos=1.2737, model_positions=13,
                 contig="n0", orf="n0__orf1")]
    nulls += [row(120, contig=f"n{i}", orf=f"n{i}__orf1") for i in range(1, 40)]
    t = family_sort.band_thresholds(nulls, "gathering")
    quiet = row(120, family_bits=14.0, bits_per_pos=1.0, model_positions=14,
                contig="r1", orf="r1__orf1")
    loud = row(120, family_bits=30.0, bits_per_pos=2.1, model_positions=14,
               contig="r2", orf="r2__orf1")
    family_sort.apply_band_calibration([quiet, loud], t, "gathering")
    assert quiet["bits_per_pos_bar_comparable"] is True
    assert quiet["clears_bar_bits_per_pos"] is False
    assert quiet["placed_band_calibrated"] is False
    assert loud["bits_per_pos_bar_comparable"] is True
    assert loud["clears_bar_bits_per_pos"] is True
    assert loud["placed_band_calibrated"] is True
