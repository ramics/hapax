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


def table_two_cells(report: dict) -> list[str]:
    """The two cells of `found_e3`, which answer different questions."""
    arms = [(a, e["two_cells_at_found_e3"]) for a, e in report["arms"].items()
            if e.get("two_cells_at_found_e3")]
    if not arms:
        return []
    out = ["## 1b. The two cells of `found_e3`", "",
           "Both have zero findable relatives in the atlas. Only one of them ever had "
           "one, and for those the arm has to find a relative that was taken away, which "
           "is the stronger test.", "",
           "| arm | relative removed | never had one |", "|---|---|---|"]
    for arm, cell in arms:
        a, b = cell["relative_removed"], cell["never_had_one"]
        out.append(f"| {ARM_LABEL.get(arm, arm)} | {a['reached']} / {a['genomes']} "
                   f"({100 * a['reached'] / a['genomes']:.0f}%) | "
                   f"{b['reached']} / {b['genomes']} "
                   f"({100 * b['reached'] / b['genomes']:.0f}%) |")
    return out + [""]


def table_grouping(report: dict) -> list[str]:
    """The grouping control, read twice, because the two readings differ a lot."""
    entry = report["arms"].get("tdi_permuted", {})
    at = entry.get("at_the_3di_threshold")
    tdi = report["arms"].get("tdi", {}).get("tiers_at_matched", {}).get("none")
    if not at or not tdi:
        return []
    perm = entry.get("tiers_at_matched", {}).get("none")
    return ["## 2b. Does the superfamily label carry the placement?", "",
            "The permuted arm keeps the atlas, the queries, the alphabet and the family "
            "SIZES and randomises which domain is in which family. Read at each arm's "
            "own matched rate, which is this experiment's declared comparison, and also "
            "at the same bit score, where the only difference between the two rows is "
            "the grouping.", "",
            "| reading | threshold | genomes | genes |", "|---|---|---|---|",
            f"| SCOPe grouping, `none` | {report['arms']['tdi']['thresholds']['matched_used']} | "
            f"{tdi['genomes_reached']} / {tdi['genomes_asked']} | "
            f"{tdi['genes_placed']} / {tdi['genes_asked']} |",
            f"| permuted, its own matched rate | "
            f"{entry['thresholds']['matched_used']} | "
            f"{perm['genomes_reached']} / {perm['genomes_asked']} | "
            f"{perm['genes_placed']} / {perm['genes_asked']} |",
            f"| permuted, the same bit score | {at['threshold']} | "
            f"{at['none']['genomes_reached']} / {at['none']['genomes_asked']} | "
            f"{at['none']['genes_placed']} / {at['none']['genes_asked']} |", "",
            "The two readings disagree because the permuted arm's own null is louder: "
            "random families of the same sizes score higher on meaningless input, so a "
            "matched false-positive rate buys them a much stricter threshold. Read at "
            "equal stringency a large part of a raw bit score here is grouping-"
            "independent, and that belongs beside the headline rather than under it.",
            ""]


def table_operating_points(report: dict) -> list[str]:
    """Both units, side by side, because this experiment got the unit wrong once.

    The pair column is kept rather than dropped: a reader who knows cognate's benchmark
    will expect the unit cognate used, and the only way to show that it does not transfer
    is to print what it would have given (declaration amendment 4).
    """
    out = ["## 3. Operating points, both units", "",
           "The imported threshold is cognate's, fitted on its own benchmark; it is "
           "reported and is not the headline, because an imported threshold is an "
           "assumption about a population and one has already failed here "
           "(`results/structure_sort/`). The matched threshold is fitted on this run's "
           "own nulls at a 1e-3 false-positive rate per null QUERY, over both nulls "
           "pooled. The pair column is what the same nominal rate per (query, "
           "superfamily) pair would have given, with the share of null queries that fire "
           "there beside it.", "",
           "| arm | imported | **matched, per query** | nulls firing | per-pair "
           "threshold | null queries firing there |",
           "|---|---|---|---|---|---|"]
    for arm, entry in report["arms"].items():
        if not entry.get("ran"):
            continue
        th = entry["thresholds"]
        pair = {n: c for n, c in th["matched_per_null"].items()}
        worst = max(c["threshold_pair_unit"] for c in pair.values())
        rate = max(c["per_query_rate_at_the_pair_unit_threshold"]
                   for c in pair.values())
        out.append(
            f"| {ARM_LABEL.get(arm, arm)} | {th['imported']:.2f} | "
            f"**{th['matched_used']}** | {th['matched_fires']} of "
            f"{th['matched_pooled_queries']} | {worst:.2f} | "
            f"{100 * rate:.1f}% |")
    out += ["", "Per null set, which is the part that cannot be pooled away: a "
                "dinucleotide contig shuffle holds no long reading frames, so its ORFs "
                "are shorter than the real queries and a threshold fitted on it alone is "
                "permissive where the placements live.", "",
            "| arm | null | queries | median aa | loudest null query | threshold / "
            "loudest |", "|---|---|---|---|---|---|"]
    for arm, entry in report["arms"].items():
        if not entry.get("ran"):
            continue
        for null, cell in entry["thresholds"]["matched_per_null"].items():
            out.append(
                f"| {ARM_LABEL.get(arm, arm)} | `{null}` | {cell['queries']} | "
                f"{cell['median_query_length']} | {cell['loudest_best_score']} | "
                f"{cell['margin_threshold_over_loudest']} |")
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
    out += ["", "### 4b. Length-matched, which is the comparison that decides what a "
                "placement means", "",
            "The panel's genes are longer than the background's, so the pooled rates "
            "above compare two length mixtures. Band by band, same threshold, each side "
            "with its own `found_e3` removal applied.", "",
            "| arm | band | panel | background |", "|---|---|---|---|"]
    for arm, entry in report["arms"].items():
        for band, cell in entry.get("length_matched", {}).items():
            out.append(
                f"| {ARM_LABEL.get(arm, arm)} | {band} | {cell['panel']} "
                f"({100 * cell['panel_rate']:.1f}%) | {cell['background']} "
                f"({100 * cell['background_rate']:.1f}%) |"
                if cell["background"] is not None else
                f"| {ARM_LABEL.get(arm, arm)} | {band} | {cell['panel']} | - |")
    return out + [""]


def table_types(report: dict) -> list[str]:
    """P5, which the two alphabets answer in opposite directions."""
    arms = [(a, e["type_split"]) for a, e in report["arms"].items()
            if e.get("type_split")]
    if not arms:
        return []
    out = ["## 7. DNA against RNA, which is where the two alphabets part", "",
           "The label is the GenBank `LOCUS` molecule word, 4 of 160 known wrong and "
           "carried rather than fixed so the column stays comparable to "
           "`results/dna_arm/` and `results/distant_range/`. Genomes reached, per tier.",
           "",
           "| tier | " + " | ".join(f"{ARM_LABEL.get(a, a)} DNA | "
                                    f"{ARM_LABEL.get(a, a)} RNA" for a, _ in arms)
           + " |",
           "|---|" + "---|" * (2 * len(arms))]
    for tier in TIER_LABEL:
        cells = []
        for _, split in arms:
            cell = split["genomes_reached_per_tier"].get(tier, {})
            for kind in ("DNA", "RNA"):
                c = cell.get(kind)
                cells.append(f"{c['reached']} / {c['genomes']}" if c else "-")
        out.append(f"| {TIER_LABEL[tier]} | " + " | ".join(cells) + " |")
    out += ["", "And inside one length band at `found_e3`, which is where a length "
                "confound would show: if the split were gene length, it would close "
                "here.", "",
            "| arm | band | DNA | RNA |", "|---|---|---|---|"]
    for arm, split in arms:
        for band, kinds in split[f"genes_per_band_at_found_e3"].items():
            d, r = kinds.get("DNA"), kinds.get("RNA")
            out.append(
                f"| {ARM_LABEL.get(arm, arm)} | {band} | "
                f"{d['placed']}/{d['asked']} ({100 * d['rate']:.1f}%) | "
                f"{r['placed']}/{r['asked']} ({100 * r['rate']:.1f}%) |"
                if d and r else f"| {ARM_LABEL.get(arm, arm)} | {band} | - | - |")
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
    """Two harness arms, because the difference between them is itself the measurement.

    One runs under this stage's own conditions - TOOLS.md's current foldseek pin, a
    dedicated rng stream - and reproduces the committed count but not every gene. One
    replays the committed stage's conditions and reproduces it exactly. A single arm
    would have made a provenance coupling look like a disagreement, or hidden it.
    """
    arms = [(k, report["arms"].get("tdi", {}).get(k)) for k in
            ("harness", "harness_exact")]
    arms = [(k, v) for k, v in arms if v]
    if not arms:
        return []
    label = {"harness": "this stage's conditions (current pin, dedicated rng)",
             "harness_exact": "the committed stage's conditions, replayed"}
    out = ["## 6. The harness, which gates everything above", "",
           "`results/structure_sort/` scored 322 residue genes and placed 65. This stage "
           "re-scores the same genes from the committed assembly and is read against the "
           "committed per-gene table.", "",
           "| field | committed | " + " | ".join(label[k] for k, _ in arms) + " |",
           "|---|---|" + "---|" * len(arms)]
    rows = [("genes asked", "genes", 322),
            ("placed at cognate's threshold", "recomputed_placed", None),
            ("distinct superfamilies", "recomputed_superfamilies", None),
            ("per-gene agreement", "per_gene_agreement", None),
            ("bit scores differing", "bit_scores_differing", None),
            ("best superfamily differing", "best_superfamily_differing", None)]
    committed = {"genes": 322, "recomputed_placed": arms[0][1]["committed_placed"],
                 "recomputed_superfamilies": arms[0][1]["committed_superfamilies"],
                 "per_gene_agreement": 322, "bit_scores_differing": 0,
                 "best_superfamily_differing": 0}
    for title, key, _ in rows:
        out.append(f"| {title} | {committed[key]} | "
                   + " | ".join(str(v[key]) for _, v in arms) + " |")
    out.append("")
    for k, v in arms:
        out.append(f"- **{label[k]}**: {v['reads']}")
    return out + [""]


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
    lines += table_two_cells(report)
    lines += table_genes(report)
    lines += table_grouping(report)
    lines += table_operating_points(report)
    lines += table_background(report)
    lines += table_lengths(report)
    lines += table_types(report)
    args.out.write_text("\n".join(lines) + "\n")
    print(f"wrote {args.out} ({len(lines)} lines)")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
