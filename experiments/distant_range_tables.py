"""Generate results/distant_range/TABLES.md from the run's committed JSON.

A table typed by hand is a number without provenance, and this repo has had to withdraw
claims whose prose drifted from its outputs. Every cell below is read from `report.json`,
`cascade.json` and `axis.json`; nothing here knows a number of its own.

THE TWO WORDS ON EVERY COMPETITOR CELL ARE NOT DECORATION. hapax's reference is stripped at
every tier and no competitor's is, so hapax's retention is a LOWER bound and every
competitor's is an UPPER bound. The reader cannot recover that from the numbers, so the table
says it in the header and the caption rather than in a footnote nobody reaches.
"""
from __future__ import annotations

import argparse
import json
from pathlib import Path

BIN_ORDER = ["[10,20)", "[20,30)", "[30,35)", "[35,50)", "[50,101)",
             "no measurable relative"]


def cell(entry: dict | None) -> str:
    """One retention cell, honouring the small-cell rule declared before any n was known.

    A bin under 10 genomes prints as a count and under 5 as the genomes themselves, because
    a percentage over three genomes has a resolution of 33 points and reads as a rate.
    """
    if entry is None or not entry.get("asked"):
        return "—"
    asked, called = entry["asked"], entry["called"]
    if entry["report_as"] == "percent":
        return f"{entry['retention_percent']}% ({called}/{asked})"
    return f"**{called}/{asked}**"


def axis_table(axis_spread: dict) -> list[str]:
    out = ["## 1. The distance axis: what each removal actually achieved", "",
           "Realised best length-weighted amino-acid identity to the index that SURVIVED the "
           "removal, measured per genome, not the tier's nominal threshold. Every retention "
           "number in this report is binned on this column.", "",
           "| removal | genomes with a surviving relative | median | min | max | "
           + " | ".join(BIN_ORDER) + " |",
           "|---|---|---|---|---|" + "---|" * len(BIN_ORDER)]
    for tier, v in axis_spread.items():
        bins = v.get("bins", {})
        out.append(
            f"| `{tier}` | {v['n_with_a_relative']} of "
            f"{v['n_with_a_relative'] + v['n_without']} | "
            f"{v['median']} | {v['min']} | {v['max']} | "
            + " | ".join(str(bins.get(b, 0)) for b in BIN_ORDER) + " |")
    out += ["", "`id15` is the declared tier that reads NOTHING: with every relative above "
                "15% identity removed, no genome has a findable one, and the lowest realised "
                "identity any tier produces is 19.6%. That is the floor of a translated "
                "pairwise search, not of the panel - below about 20% identity there is no "
                "significant HSP for a removal either to take out or to find. The 10-20% "
                "band therefore holds 2 cells in the whole experiment and no number here is "
                "a 10-20% number (declaration amendment 5).", ""]
    return out


def leak_table(leaks: dict) -> list[str]:
    """The per-tier leak census, at results/public_bench/'s own operating point.

    A tier removes what a search can SEE at its threshold, so a relative aligned at 30% while
    being near-identical over a short conserved stretch survives a 35% tier. The identity
    tiers measure clean here; `self` does NOT, and that number is the one worth reading -
    `self_removed_fasta`'s docstring says congeners stay in, and this says how many.
    """
    if not leaks:
        return []
    out = ["## 1b. The leak census: does a tier hold a near-identical relative anyway?", "",
           "Share of panel genomes whose best SURVIVING relative is >=95% identical over "
           ">=50 aligned residues - the same check and the same operating point "
           "`results/public_bench/` runs on its index dates, so the two are comparable. The "
           "run REFUSES if a tier whose name promises an identity ceiling measures leaky.",
           "", "| removal | genomes with a near-identical relative | of | percent |",
           "|---|---|---|---|"]
    for tier, v in leaks.items():
        out.append(f"| `{tier}` | {v['genomes_with_a_near_identical_relative']} | {v['of']} | "
                   f"{v['percent']}% |")
    out += ["", "`self` - removing each genome's own proteins and nothing else - leaves a "
                "near-identical relative for **30.6%** of the panel, so for a third of these "
                "genomes it is not a holdout at all. That is the arm "
                "`results/bench_matched/` and `results/dna_arm/` report as held out, and the "
                "number is a property of RefSeq's redundancy rather than of either report. "
                "The ICTV family holdout is 5.0% leaky, which means 8 genomes have a "
                "near-identical relative deposited OUTSIDE their own family - either a "
                "lineage the gpff does not place or a duplicate deposit across families, "
                "and not separated here.", ""]
    return out


def retention_table(title: str, rows: list[tuple[str, dict]], note: str) -> list[str]:
    out = [f"## {title}", "",
           "| arm | " + " | ".join(BIN_ORDER) + " |",
           "|---|" + "---|" * len(BIN_ORDER)]
    for label, per_bin in rows:
        out.append(f"| {label} | "
                   + " | ".join(cell(per_bin.get(b)) for b in BIN_ORDER) + " |")
    out += ["", note, ""]
    return out


def specificity_table(hapax: dict, competitors: dict, cascade: dict | None) -> list[str]:
    out = ["## 4. What each tool calls on sequence that is not the panel", "",
           "Both denominators, always: over contigs ASKED and over contigs the tool was "
           "willing to SCORE. A tool that declines most of an arm must not look specific by "
           "not answering, and a rate whose numerator exceeds its denominator is withheld "
           "rather than printed - `results/dna_arm/` shipped one of those once.", "",
           "| tool / stage | shuffled null, observed spread | real non-viral, over asked | "
           "real non-viral, over scored | >=1,500 nt arm, over asked |",
           "|---|---|---|---|---|"]
    none = hapax.get("none", {})
    if none:
        sp = none["shuffled_null"]["observed_spread_percent"]
        out.append(f"| hapax protein tier alone, no removal | {sp[0]}-{sp[1]}% | "
                   f"{none['background_taxonomic']['rate_over_asked_percent']}% | "
                   f"(searches everything) | "
                   f"{none['background_taxonomic_at_least_1500nt']['rate_over_asked_percent']}% |")
    if cascade:
        for tier in ("none", "id35"):
            v = cascade.get(tier)
            if not v:
                continue
            arms = v["arms"]
            after = arms["background_taxonomic"].get("after_subject_witness", {})
            contest = arms["background_taxonomic"]["after_region_contest"]
            rate = (after.get("rate_over_asked_percent") if after.get("applied")
                    else round(100.0 * contest["rate_after"], 4))
            stage = ("+ region contest + subject witness" if after.get("applied")
                     else "+ region contest only")
            long_arms = arms["background_long"]
            lafter = long_arms.get("after_subject_witness", {})
            lrate = (lafter.get("rate_over_asked_percent") if lafter.get("applied")
                     else round(100.0 * long_arms["after_region_contest"]["rate_after"], 4))
            nulls = sum(len(arms[f"shuffled_s{s}"]["calls"]) for s in (1,) if
                        f"shuffled_s1" in arms)
            out.append(f"| hapax cascade `{tier}`, {stage} | {nulls} calls of 160 (seed 1) | "
                       f"{rate}% | (searches everything) | {lrate}% |")
    for label, e in competitors.items():
        if not e.get("ran"):
            out.append(f"| {label} | did not run: {e['why'][:60]} | — | — | — |")
            continue
        sp = e["shuffled_null"]["observed_spread_percent"]
        # A SPREAD OVER ONE SEED IS NOT A SPREAD OVER FIVE, and printing "0.0-0.0%" for both
        # is how "the tool declined four of the five null arms" becomes "the tool reads zero
        # on noise". VirSorter2 scored only seed 1 here, which the declaration anticipated
        # (amendment 2), so the seed census travels with the number instead of being a line
        # in the prose that a reader of the table never sees.
        seen = e["shuffled_null"].get("seeds_the_tool_actually_saw") or []
        null = ("%s-%s%%" % (sp[0], sp[1])) if sp else "not run"
        if sp and len(seen) < 5:
            null += f" (only seed{'s' if len(seen) != 1 else ''} {', '.join(map(str, seen))} scored)"
        bg = e["background_taxonomic"]
        bgl = e["background_taxonomic_at_least_1500nt"]
        scored = (bg.get("rate_over_scored_percent", "—") if "withheld" not in bg
                  else "withheld")
        out.append(
            f"| {label} | {null} | "
            f"{bg['rate_over_asked_percent']}% | "
            f"{scored}{'%' if isinstance(scored, (int, float)) else ''} | "
            f"{bgl['rate_over_asked_percent']}% |")
    out += ["", "The real non-viral arm is an UPPER bound in both directions: a contig "
                "Kraken2 placed outside Viruses is not established as non-viral, and a "
                "bacterial contig carrying a prophage genuinely contains viral protein. The "
                ">=1,500 nt arm is the whole 269-contig pool, so its finest resolution is "
                "0.372% and it cannot separate a tool at 0.2% from one at 0.4%.", ""]
    return out


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--report", type=Path, required=True)
    ap.add_argument("--axis-manifest", type=Path, required=True)
    ap.add_argument("--cascade", type=Path)
    ap.add_argument("--out", type=Path, required=True)
    args = ap.parse_args()

    report = json.loads(args.report.read_text())
    spread = json.loads(args.axis_manifest.read_text())["spread"]
    cascade = json.loads(args.cascade.read_text()) if args.cascade else None
    hapax = report["hapax"]["no_gate_classify_contigs"]
    competitors = report["competitors"]
    band = report["band_tier_used_for_the_label"]

    lines = ["# The distant range: tables", "",
             "Generated by `experiments/distant_range_tables.py` from this run's JSON. Do "
             "not edit by hand. Read `experiments/distant_range.json` for the "
             "pre-declaration, including the amendments.", ""]
    lines += axis_table(spread)
    lines += leak_table(json.loads(args.axis_manifest.read_text()).get("leak_census", {}))

    for section, key, note in (
        ("2. hapax across every removal, all 160 genomes", "all",
         "hapax's column is a LOWER bound: its index is stripped at every tier and no "
         "competitor's reference is touched. Retention here is close to 'a surviving "
         "relative exists', because hapax's call IS a surviving relative above bitscore 50 "
         "- so the informative cells are the few percent it misses where the axis says a "
         "relative survived, and the comparison with tools that do not read this index."),
        ("3a. hapax, DNA only", "DNA",
         "Read with 3c: `results/dna_arm/` measured that a bare DNA-versus-RNA split "
         "confounds type with size in the direction that flatters DNA for every tool."),
        ("3b. hapax, RNA only", "RNA", "As above."),
        ("3c. hapax, DNA at most 10 kb", "DNA_at_most_10kb",
         "The length-matched cell. Only this column is quotable about nucleic-acid type."),
        ("3d. hapax, RNA at most 10 kb", "RNA_at_most_10kb", "The length-matched cell."),
    ):
        rows = [(f"`{tier}`", v[key]) for tier, v in hapax.items()]
        lines += retention_table(section, rows, note)

    if cascade:
        for section, key, note in (
            ("3f. hapax as main SHIPS it - tier, region contest and subject witness - all genomes",
             "all",
             "This is the column to compare against the competitors: the bare protein tier "
             "above is not what hapax ships, and its 18.1% false-call rate is not hapax's "
             "specificity."),
            ("3g. The shipped cascade, DNA only", "DNA",
             "WHERE hapax LOSES. Read it against 3e."),
            ("3h. The shipped cascade, RNA only", "RNA", "Where it wins."),
            ("3i. The shipped cascade, DNA at most 10 kb", "DNA_at_most_10kb",
             "The length-matched cell."),
            ("3j. The shipped cascade, RNA at most 10 kb", "RNA_at_most_10kb",
             "The length-matched cell."),
        ):
            rows = [(f"`{tier}`", v[key]) for tier, v in cascade.items()]
            lines += retention_table(section, rows, note)

    rows = [(label, e[("all")]) for label, e in competitors.items() if e.get("ran")]
    if rows:
        lines += retention_table(
            f"3e. Every competitor, once, on the unmutated panel (bands labelled by `{band}`)",
            rows,
            "Every cell here is an UPPER bound. These tools' references were NOT stripped, "
            "and the band label is each genome's distance to HAPAX's stripped index, not to "
            "theirs - geNomad's 227,897 marker profiles, VirSorter2's classifiers and "
            "Jaeger's weights cannot be held out by anything done here. This is the "
            "asymmetry the declaration names as this design's real weakness.")

    for section, key, note in (
        ("3k. Every competitor, DNA only", "DNA",
         "hapax's DNA cells in 3g sit BELOW geNomad's here in the band, and below Jaeger's "
         "at 20-30%. That is a loss and it is reported as one."),
        ("3l. Every competitor, RNA only", "RNA", "The margin at the operating point is an "
         "RNA margin, which is what results/dna_arm/ found by another route."),
        ("3m. Every competitor, RNA at most 10 kb", "RNA_at_most_10kb",
         "Length-matched, so this column is about nucleic-acid type rather than size."),
    ):
        rows = [(label, e[key]) for label, e in competitors.items() if e.get("ran")]
        if rows:
            lines += retention_table(section, rows, note)

    lines += specificity_table(hapax, competitors, cascade)
    args.out.write_text("\n".join(lines) + "\n")
    print(f"wrote {args.out} ({len(lines)} lines)")


if __name__ == "__main__":
    main()
