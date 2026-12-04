"""The tables for `results/family_floor/`, generated from the run's own JSON.

WHY THIS IS A SCRIPT AND NOT TYPED INTO THE REPORT. A number typed into a figure is a
number without provenance, and this repository has had to withdraw claims whose prose
drifted from its outputs. Every table below is read out of `family_sort.py`'s manifest, so
a re-run moves the report and a reader can regenerate it.

WHAT IT REPORTS, AND WHY IN THIS ORDER. The question the run answers is what lowering the
stage's contig-length floor buys -- and the answer the run arrived at is that the floor is
redundant with the amino-acid one and was dropped entirely, so the contig table comes
first, is in the units the floor is stated in, and has a band below 300 nt rather than a
refusal there. The gene-length table comes second because it
is where the honesty lives: placement at a fixed cutoff is a strong function of query
length, and the short bands are both where the new sequence is and where the control has
to be read before the number beside it means anything. The two columns a reader must see
together are the raw placement share and the share that survives the band's own null.

Usage:
  python3 -I experiments/family_floor_report.py \\
      --json results/family_floor/family_sort_s1.json \\
      --out results/family_floor/TABLES.md
"""
from __future__ import annotations

import argparse
import json
from pathlib import Path


def pct(x) -> str:
    """A share as a percentage, or an em dash. An absent value is never a zero here."""
    return "—" if x is None else f"{100.0 * float(x):.2f}%"


def num(x) -> str:
    return "—" if x is None else f"{int(x):,}"


def bits(x, places: int = 1) -> str:
    """A bar in bits, or the words for the two different kinds of blank.

    `profile_bar_bits` is None both when the null reached nothing above the curated cutoff
    and when the band had no null to read, and those are opposite findings. The caller
    passes the band so this can say which.
    """
    return "—" if x is None else f"{float(x):.{places}f}"


def contig_table(doc: dict) -> str:
    rows = doc["band_calibration"]["by_contig_length"]
    out = ["| contig length (nt) | contigs scored | with a gene ≥ min-aa | with a family call "
           "| still unknown | share called |",
           "|---|---|---|---|---|---|"]
    for r in rows:
        out.append(f"| {r['nt_band']} | {num(r['contigs_scored'])} | "
                   f"{num(r['contigs_with_a_gene'])} | "
                   f"{num(r['contigs_with_a_calibrated_call'])} | "
                   f"{num(r['contigs_still_unknown'])} | "
                   f"{pct(r['calibrated_call_share'])} |")
    tot = {k: sum(r[k] or 0 for r in rows) for k in
           ("contigs_scored", "contigs_with_a_gene", "contigs_with_a_calibrated_call",
            "contigs_still_unknown")}
    share = (tot["contigs_with_a_calibrated_call"] / tot["contigs_scored"]
             if tot["contigs_scored"] else None)
    out.append(f"| **all** | **{num(tot['contigs_scored'])}** | "
               f"{num(tot['contigs_with_a_gene'])} | "
               f"**{num(tot['contigs_with_a_calibrated_call'])}** | "
               f"**{num(tot['contigs_still_unknown'])}** | **{pct(share)}** |")
    return "\n".join(out)


def ncmp(r: dict) -> str:
    """How many calls the bits-per-position channel could not judge, or why that is moot.

    In a band where the null placed nothing above the curated cutoff there is no
    bits-per-position bar to be comparable OR incomparable to, and printing the band's
    whole placed count under "the null could not speak to it" would read as a limitation
    of the matching rule when it is just the clean case restated. The two are different
    findings and the column says which.
    """
    if not r["calibrated"]:
        return "uncalibrated"
    if r["profile_bar_bits_per_pos"] is None:
        return "no bar to compare to"
    return num(r["bits_per_pos_bar_not_comparable"])


def gene_table(doc: dict) -> str:
    rows = doc["band_calibration"]["by_gene_length"]
    out = ["| gene length (aa) | genes asked | placed, raw | placed, over its band's null "
           "| same, bits/position bar read band-wide | withdrawn by the null "
           "| null could not speak to it | null genes | null false-call rate "
           "| bar (bits) | bar (bits/position) |",
           "|---|---|---|---|---|---|---|---|---|---|---|"]
    for r in rows:
        bar = ("no bar needed" if r["calibrated"] and r["profile_bar_bits"] is None
               else "uncalibrated" if not r["calibrated"]
               else bits(r["profile_bar_bits"]))
        out.append(f"| {r['aa_band']} | {num(r['genes_asked'])} | "
                   f"{num(r['placed_either_arm_raw'])} "
                   f"({pct(r['placed_either_arm_raw_share'])}) | "
                   f"{num(r['placed_calibrated'])} ({pct(r['placed_calibrated_share'])}) | "
                   f"{num(r['placed_calibrated_band_wide'])} "
                   f"({pct(r['placed_calibrated_band_wide_share'])}) | "
                   f"{num(r['lost_to_the_band_null'])} | "
                   f"{ncmp(r)} | "
                   f"{num(r['null_genes'])} | "
                   f"{pct(r['null_false_call_rate_at_gathering'])} | {bar} | "
                   f"{'uncalibrated' if not r['calibrated'] else bits(r['profile_bar_bits_per_pos'], 4)} |")
    return "\n".join(out)


def headline(doc: dict) -> str:
    bc = doc["band_calibration"]
    c = doc["census"]
    contigs = bc["by_contig_length"]
    scored = sum(r["contigs_scored"] for r in contigs)
    called = sum(r["contigs_with_a_calibrated_call"] for r in contigs)
    raw = sum(r["contigs_with_a_raw_call"] for r in contigs)
    return "\n".join([
        "| | |",
        "|---|---|",
        f"| contigs in the re-derived pile | {num(doc['parameters']['contigs_selected_by_name'])} |",
        f"| contig-length floor this run used | "
        f"{'none' if doc['parameters']['min_contig_nt'] is None else num(doc['parameters']['min_contig_nt']) + ' nt'} |",
        f"| shortest-gene floor (aa) | {num(doc['parameters']['min_aa'])} |",
        f"| contigs scored | {num(scored)} |",
        f"| genes asked | {num(c['orfs_asked'])} |",
        f"| genes placed at the curated cutoff, raw | {num(c['profile_placed_at_gathering'])} "
        f"({pct(c['profile_share_at_gathering'])}) |",
        # EITHER ARM, so that the row below it is the same quantity minus the control.
        # The profile-only row above is not: a calibrated count that includes the pairwise
        # arm read against a profile-only raw count comes out HIGHER than the raw number
        # it is supposed to be a subset of, which is how a reader concludes the control
        # added calls.
        f"| genes placed by either arm, raw | {num(sum(r['placed_either_arm_raw'] for r in bc['by_gene_length']))} |",
        f"| genes placed over their own band's null | {num(bc['calibrated_total'])} |",
        f"| the same, with the bits/position bar read band-wide | "
        f"{num(bc['calibrated_total_band_wide'])} |",
        f"| raw placements withdrawn by a band null | {num(bc['failed_the_band_null'])} |",
        f"| genes in a band too thin to calibrate | {num(bc['in_an_uncalibrated_band'])} |",
        f"| contigs with any raw call | {num(raw)} |",
        f"| **contigs with a call that beats its band's null** | **{num(called)}** |",
        f"| **contigs still unknown** | **{num(scored - called)}** |",
    ])


def bar_spread(doc: dict, null_table: Path) -> str:
    """How far each band's bar moves when it is read from one shuffle instead of three.

    WHY THIS IS HERE AND NOT A SECOND RUN. The bar is a MAXIMUM over a seeded null, so it
    is the one number in this report that depends on the random draw -- and the committed
    stage ran one seed on the stated grounds that the seed drove only the shuffle, which
    was true while the shuffle set no threshold. It now sets every threshold. Re-running
    the whole stage per seed is hours of search for a question about the control, whereas
    the replicates inside one run are independent draws over the same contigs: reading the
    bar from each separately says how much of it is the draw. It is not a seed sweep and
    is not reported as one -- the contigs are shared across replicates, so this
    understates the spread a fresh seed would give -- but a spread that is already wide
    here is decisive, and one that is narrow bounds the question rather than answering it.
    """
    import collections
    import csv as _csv

    if not null_table.exists():
        return ("The shuffled arm's table is not beside this manifest, so the bars cannot "
                "be recomputed and their spread across replicates is not reported. That "
                "is a missing file, not a narrow spread.")
    per_rep: dict[str, dict[str, list[float]]] = collections.defaultdict(
        lambda: collections.defaultdict(list))
    # REPLICATES ARE COUNTED OVER EVERY NULL GENE AND NOT OVER THE PLACED ONES. A clean
    # null has no placed rows at all, and deriving the replicate count from those would
    # report "one replicate, spread unmeasured" for a run whose actual finding is that no
    # bar was needed anywhere. Those are opposite readings of the same control.
    reps: set[str] = set()
    with null_table.open() as fh:
        for r in _csv.DictReader(fh, delimiter="\t"):
            rep = r["contig"].rsplit("__r", 1)[-1] if "__r" in r["contig"] else "1"
            reps.add(rep)
            if r.get("placed_at_gathering") != "True" or not r.get("family_bits"):
                continue
            per_rep[r["aa_band"]][rep].append(float(r["family_bits"]))
    reps = sorted(reps)
    if len(reps) < 2:
        return ("One shuffle replicate, so there is no within-run spread to read. The "
                "bar's dependence on the draw is unmeasured, which is an open item and "
                "not a null result.")
    if not per_rep:
        return (f"The shuffled arm placed nothing in any band at the reported operating "
                f"point, over {len(reps)} replicates, so there is no bar anywhere and "
                f"nothing for the draw to move. The curated cutoff carried every call "
                f"on its own.")
    out = ["| gene length (aa) | bar from all replicates | per-replicate bars | spread |",
           "|---|---|---|---|"]
    for band in doc["band_calibration"]["by_gene_length"]:
        label = band["aa_band"]
        got = per_rep.get(label, {})
        bars = [max(got[r]) for r in reps if got.get(r)]
        if not bars:
            out.append(f"| {label} | — | the null placed nothing in this band | — |")
            continue
        out.append(f"| {label} | {bits(band['profile_bar_bits'])} | "
                   f"{', '.join(f'{b:.1f}' for b in sorted(bars))} | "
                   f"{max(bars) - min(bars):.1f} |")
    return "\n".join(out)


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--seed", type=int, default=1, help="unused; the convention requires it")
    ap.add_argument("--json", type=Path, required=True)
    ap.add_argument("--out", type=Path, required=True)
    args = ap.parse_args()
    doc = json.loads(args.json.read_text())
    if "band_calibration" not in doc:
        raise SystemExit(
            f"{args.json} has no `band_calibration`. It was written by a version of "
            f"family_sort.py from before the per-band null, and generating a floor report "
            f"without one would report a short-gene placement share against a control "
            f"calibrated by long genes. Re-run the stage rather than reading this file.")
    bc = doc["band_calibration"]
    body = "\n\n".join([
        "<!-- generated by experiments/family_floor_report.py; do not edit by hand -->",
        "## The run", headline(doc),
        "## By contig length, which is the unit the floor is stated in", contig_table(doc),
        "## By gene length, which is the unit the null has to be read in", gene_table(doc),
        "## How much of the bar is the random draw",
        bar_spread(doc, args.json.parent
                   / Path(doc.get("null_table", {}).get("path", "x")).name),
        "## The two readings of the bits-per-position bar",
        f"A call must clear BOTH profile bars: raw bits and bits per model position. They "
        f"bite on different calls — a raw-bits bar alone publishes a weak hit on a long "
        f"model and discards a strong one on a short model — and the run manifest records "
        f"how many each withdrew per band.\n\n"
        f"**Bits per position is a ratio, so a bar read off it needs the denominator it "
        f"came from.** Pfam model lengths span nearly two orders of magnitude, so the "
        f"loudest bits-per-position score a shuffled null reaches is set by the shortest "
        f"model it happened to hit, and that bar withdraws calls on long models it cannot "
        f"be compared to. The reported reading therefore matches model length within "
        f"{bc['model_length_factor']}× and **declines** where the null placed nothing on "
        f"a comparable model — which is not a free pass, because the raw-bits bar and the "
        f"curated cutoff both still apply. The band-wide column above is the unmatched "
        f"reading. It is stricter, and it is printed beside the matched one because "
        f"matching restores calls and so runs in the direction that flatters this "
        f"stage.\n\nBars are read at "
        f"`{bc['read_at']}`, from at least {bc['min_null_per_band']} shuffled genes in "
        f"the same band, with {doc['parameters']['null_replicates']} shuffle(s) per "
        f"contig. **A band with more null genes gets a stricter bar, because the bar is "
        f"a maximum**, so its calibrated share is biased down relative to a thinner "
        f"band's: read `null genes` before comparing two rows. "
        f"Atlas `{doc['atlas']['sha256_16']}`, {num(doc['atlas']['models_searched'])} "
        f"models; pairwise reference `{doc['pairwise_reference']['sha256_16']}`, "
        f"{num(doc['pairwise_reference']['sequences'])} sequences. "
        f"Script `{doc['script_sha256']}`, git `{doc['git_sha']}`, "
        f"dirty: {doc['tree_dirty']}.",
    ])
    args.out.parent.mkdir(parents=True, exist_ok=True)
    args.out.write_text(body + "\n")
    print(body)


if __name__ == "__main__":
    main()
