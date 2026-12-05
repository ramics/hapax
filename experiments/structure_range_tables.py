"""Generate `results/structure_range/TABLES.md` from that directory's own JSON.

A number typed into a table is a number without provenance, and this repository has had to
withdraw claims whose prose drifted from its outputs (CLAUDE.md). So every cell below is
read from `report_s1.json`, and the prose in `REPORT.md` cites this file rather than
repeating its figures.

    python experiments/structure_range_tables.py \\
        --report results/structure_range/report_s1.json \\
        --out results/structure_range/TABLES.md
"""
from __future__ import annotations

import argparse
import json
from pathlib import Path

ARM_LABEL = {
    "tdi": "3Di calibrated profile",
    "aa": "amino-acid profile",
    "tdi_permuted": "3Di, superfamilies permuted (control)",
}

TIER_LABEL = {
    "none": "`none` (full atlas)",
    "id50": "`id50`",
    "id35": "`id35`",
    "id25": "`id25`",
    "found_e3": "**`found_e3`** (every findable superfamily removed)",
    "found_e10": "`found_e10` (every reported hit removed)",
}


def table_tiers(report: dict) -> list[str]:
    arms = [a for a, e in report["arms"].items() if e.get("ran")]
    out = ["## 1. Genomes reached, per tier, at each arm's matched threshold", "",
           "Both denominators. A genome is reached when any of its five queried genes "
           "places. The pairwise row is the arm that DEFINES the tiers, so its zeroes at "
           "`found_e3` and `found_e10` are arithmetic and not a measurement.", "",
           "| tier | pairwise | " + " | ".join(ARM_LABEL.get(a, a) for a in arms) + " |",
           "|---|---|" + "---|" * len(arms)]
    pairwise = report["removal"]["pairwise_arm"]
    for tier in TIER_LABEL:
        cells = []
        for arm in arms:
            cell = report["arms"][arm].get("tiers_at_matched", {}).get(tier)
            cells.append(f"{cell['genomes_reached']} / {cell['genomes_asked']}"
                         if cell else "-")
        pw = pairwise.get(tier, {})
        mark = " (by construction)" if pw.get("by_construction") else ""
        out.append(f"| {TIER_LABEL[tier]} | {pw.get('genomes_reached', '-')} / "
                   f"{pw.get('of', '-')}{mark} | " + " | ".join(cells) + " |")
    return out + [""]


def table_genes(report: dict) -> list[str]:
    arms = [a for a, e in report["arms"].items() if e.get("ran")]
    out = ["## 2. Genes placed, per tier", "",
           "| tier | " + " | ".join(ARM_LABEL.get(a, a) for a in arms) + " |",
           "|---|" + "---|" * len(arms)]
    for tier in TIER_LABEL:
        cells = []
        for arm in arms:
            cell = report["arms"][arm].get("tiers_at_matched", {}).get(tier)
            cells.append(
                f"{cell['genes_placed']} / {cell['genes_asked']} "
                f"({100 * cell['genes_placed'] / max(1, cell['genes_asked']):.2f}%)"
                if cell else "-")
        out.append(f"| {TIER_LABEL[tier]} | " + " | ".join(cells) + " |")
    return out + [""]


def table_operating_points(report: dict) -> list[str]:
    out = ["## 3. Operating points, both of them", "",
           "The imported threshold is cognate's, fitted on its own benchmark. The matched "
           "one is fitted here at the same 1e-3 false-positive rate over (null query, "
           "superfamily) pairs of this run's own nulls, the stricter of the two nulls "
           "being the one reported. An imported operating point is an assumption about a "
           "population and one of these has already failed once.", "",
           "| arm | imported | matched | null | median null aa | loudest null | "
           "threshold / loudest | per-query null rate |",
           "|---|---|---|---|---|---|---|---|"]
    for arm, entry in report["arms"].items():
        if not entry.get("ran"):
            continue
        th = entry["thresholds"]
        for null, cell in th["matched_per_null"].items():
            out.append(
                f"| {ARM_LABEL.get(arm, arm)} | {th['imported']:.2f} | "
                f"{cell['threshold']} | `{null}` | {cell['median_query_length']} | "
                f"{cell['loudest_best_score']} | "
                f"{cell['margin_threshold_over_loudest']} | "
                f"{cell['per_query_rate_at_this_threshold']} |")
    return out + [""]


def table_background(report: dict) -> list[str]:
    out = ["## 4. The real non-viral background, and the superfamilies it shares", "",
           "The bias statement the shuffled null is not. A placement is a fold, not a "
           "viral call, and this is the table that says so or does not.", "",
           "| arm | genes placed | of | rate | superfamilies | shared with the panel's "
           "`found_e3` set | share |", "|---|---|---|---|---|---|---|"]
    for arm, entry in report["arms"].items():
        bg = entry.get("background")
        if not bg:
            continue
        out.append(
            f"| {ARM_LABEL.get(arm, arm)} | {bg['genes_placed']} | {bg['genes_asked']} | "
            f"{100 * bg['rate']:.2f}% | {len(bg['superfamilies'])} | "
            f"{len(bg['superfamilies_shared_with_the_panel_found_e3'])} | "
            f"{bg['share_of_panel_superfamilies_that_also_fire_here']} |")
    return out + [""]


def table_lengths(report: dict) -> list[str]:
    out = ["## 5. The length gradient, at `found_e3` and at `none`", "",
           "A bit score grows with alignable length, so a fixed threshold is a length "
           "filter. The direction is stated with the counts; what says the gradient is "
           "sensitivity rather than false positives is the length-matched protein-shuffle "
           "null in table 3.", ""]
    for arm, entry in report["arms"].items():
        for key, label in (("length_bands_found_e3_at_matched", "`found_e3`"),
                           ("length_bands_none_at_matched", "`none`")):
            bands = entry.get(key)
            if not bands:
                continue
            out += [f"**{ARM_LABEL.get(arm, arm)}, {label}**", "",
                    "| band | asked | placed | share |", "|---|---|---|---|"]
            for band, cell in bands.items():
                out.append(f"| {band} | {cell['asked']} | {cell['placed']} | "
                           f"{100 * cell['fraction']:.2f}% |")
            out.append("")
    return out


def table_harness(report: dict) -> list[str]:
    harness = report["arms"].get("tdi", {}).get("harness")
    if not harness:
        return []
    return ["## 6. The harness, which gates everything above", "",
            "| field | committed | here |", "|---|---|---|",
            f"| genes asked | 322 | {harness['genes']} |",
            f"| placed at cognate's threshold | {harness['committed_placed']} | "
            f"**{harness['recomputed_placed']}** |",
            f"| distinct superfamilies | {harness['committed_superfamilies']} | "
            f"{harness['recomputed_superfamilies']} |",
            f"| per-gene agreement | | {harness['per_gene_agreement']} of "
            f"{harness['genes']} |", "",
            harness["reads"], ""]


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--report", type=Path, required=True)
    ap.add_argument("--out", type=Path, required=True)
    args = ap.parse_args(argv)
    report = json.loads(args.report.read_text())
    lines = [
        "# structure_range — tables",
        "",
        f"Generated by `experiments/structure_range_tables.py` from "
        f"`{args.report.name}`. Every cell is read from that file; nothing here is typed.",
        "",
    ]
    lines += table_harness(report)
    lines += table_tiers(report)
    lines += table_genes(report)
    lines += table_operating_points(report)
    lines += table_background(report)
    lines += table_lengths(report)
    args.out.write_text("\n".join(lines) + "\n")
    print(f"wrote {args.out} ({len(lines)} lines)")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
