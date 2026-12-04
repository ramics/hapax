#!/usr/bin/env python3
"""Generate results/false_call_cut/TABLES.md from the committed result JSONs.

WHY GENERATED. CLAUDE.md: a figure or a table is generated from committed result files,
never hand-written, because a number typed into a table is a number without provenance and
this repo has withdrawn claims whose prose drifted from its outputs. The REPORT.md beside
this file carries the prose and quotes these tables; nothing in it is typed except prose.
"""
from __future__ import annotations

import argparse
import json
from pathlib import Path

ARM_LABEL = {
    "contest": "the region contest alone (results/region_contest/, shipped)",
    "B_subject_witness": "+ arm B, the subject witness",
    "C_corroboration_min900": "+ arm C, a second viral region above 900 nt",
    "C_corroboration_min1500": "+ arm C, a second viral region above 1,500 nt",
    "D_dominance_f0.25": "+ arm D, viral share of explained span >= 0.25",
    "D_dominance_f0.5": "+ arm D, viral share >= 0.5",
    "D_dominance_f0.75": "+ arm D, viral share >= 0.75",
}
ORDER = ["contest", "B_subject_witness", "C_corroboration_min900",
         "C_corroboration_min1500", "D_dominance_f0.25", "D_dominance_f0.5",
         "D_dominance_f0.75"]


def pct(x, places=3):
    return "—" if x is None else f"{100 * x:.{places}f}%"


def arm_rows(e: dict) -> list[tuple[str, int, float]]:
    rows = [("contest", e["contest_baseline_called"], e["contest_baseline_rate"])]
    for k in ORDER[1:]:
        if k in e["arms"]:
            rows.append((k, e["arms"][k]["called_after"], e["arms"][k]["rate_after"]))
    for k in sorted(e["arms"]):
        if k not in ORDER:
            rows.append((k, e["arms"][k]["called_after"], e["arms"][k]["rate_after"]))
    return rows


def section_background(out: list, runs: dict) -> None:
    out.append("## 1. The false-call rate on real sequence from the same water\n")
    out.append("Every rate is over what the route was **asked**, never over the rows it "
               "wrote.\n")
    for cmp_name, d in runs.items():
        for arm in ("background_taxonomic", "background_rrna"):
            if arm not in d["arms"]:
                continue
            e = d["arms"][arm]
            out.append(f"\n### `{arm}`, comparator `{cmp_name}` — "
                       f"{e['asked']:,} contigs asked\n")
            out.append("| rule | calls | rate |")
            out.append("|---|---:|---:|")
            out.append(f"| before the contest (the protein tier as PR #76 left it) | "
                       f"{e['called_before_the_contest']:,} | "
                       f"{pct(e['called_before_the_contest'] / e['asked'])} |")
            for k, n, r in arm_rows(e):
                out.append(f"| {ARM_LABEL.get(k, k)} | {n:,} | {pct(r)} |")


def section_ladder(out: list, runs: dict) -> None:
    out.append("\n## 2. What each arm costs on the divergence ladder, split by "
               "nucleic-acid type\n")
    out.append("The split is not decoration: `results/bench_matched/` measured that the "
               "whole margin over the published tools is an **RNA** margin, so an arm that "
               "keeps the DNA genomes and loses the RNA ones has taken the entire result "
               "while leaving the aggregate survivable.\n")
    for cmp_name, d in runs.items():
        for which in ("in_index", "heldout_index"):
            if which not in d.get("panel", {}):
                continue
            tbl = d["panel"][which]
            arms = [k for k in ORDER if k in tbl.get("r20", {})]
            arms += [k for k in sorted(tbl.get("r20", {})) if k not in ORDER]
            out.append(f"\n### {which.replace('_', ' ')}, comparator `{cmp_name}` — "
                       f"% of rung sequences called (all / RNA / DNA)\n")
            out.append("| rung | " + " | ".join(ARM_LABEL.get(a, a) for a in arms) + " |")
            out.append("|---" * (len(arms) + 1) + "|")
            for rung in sorted(tbl, key=lambda r: (r == "shuffled", r)):
                cells = []
                for a in arms:
                    v = tbl[rung].get(a, {})
                    cells.append(f"{v.get('percent_all', '—')} / "
                                 f"{v.get('percent_RNA', '—')} / "
                                 f"{v.get('percent_DNA', '—')}")
                out.append(f"| {rung} | " + " | ".join(cells) + " |")


def section_positives(out: list, runs: dict, positives: dict | None) -> None:
    out.append("\n## 3. What each arm costs on real viral contigs at this sample's "
               "lengths\n")
    out.append("The ladder cannot answer this and that was declared before anything ran: "
               "every ladder sequence is a whole published genome of 1,027 to 97,065 nt "
               "carrying many genes, while the sequence this tool is pointed at is a 634 nt "
               "contig carrying one. Three positive sets, each wrong in a different "
               "direction, all reported — `experiments/viral_positive_sets.py` has the "
               "reasoning.\n")
    if positives:
        out.append("| set | contigs | median nt | under 1,500 nt |")
        out.append("|---|---:|---:|---:|")
        for k, v in positives.get("lengths", {}).items():
            out.append(f"| `{k}` | {v['contigs']} | {v['median_nt']} | "
                       f"{v['under_1500_nt']} |")
        out.append("")
    for cmp_name, d in runs.items():
        for arm in ("kraken2_viral", "near_reference_viral",
                    "near_reference_viral_clean"):
            if arm not in d["arms"]:
                continue
            e = d["arms"][arm]
            out.append(f"\n### `{arm}`, comparator `{cmp_name}` — "
                       f"{e['asked']} contigs, all with a viral hit at the operating "
                       f"point\n")
            out.append("| rule | kept | retained |")
            out.append("|---|---:|---:|")
            for k, n, r in arm_rows(e):
                out.append(f"| {ARM_LABEL.get(k, k)} | {n} | {pct(r, 1)} |")


def section_holdout(out: list, runs: dict) -> None:
    out.append("\n## 4. The withheld genome — the one check that can refuse an arm "
               "outright\n")
    for cmp_name, d in runs.items():
        h = d.get("holdout")
        if not isinstance(h, dict) or "state" in h:
            continue
        out.append(f"\n### comparator `{cmp_name}`\n")
        keys = sorted({k for rec in h.values() for k in rec if k.endswith("_kept")})
        out.append("| contig | nt | call | identity | bits | surviving regions | "
                   + " | ".join(k[:-5] for k in keys) + " |")
        out.append("|---" * (6 + len(keys)) + "|")
        for name, rec in sorted(h.items()):
            c = rec.get("call", {})
            out.append(
                f"| `{name}` | {rec.get('contig_nt')} | {c.get('subject', '—')} | "
                f"{c.get('pident', '—')}% | {c.get('bits', '—')} | "
                f"{rec.get('surviving_regions', '—')} | "
                + " | ".join("kept" if rec.get(k) else "**REJECTED**" for k in keys) + " |")


def section_census(out: list, census: dict | None) -> None:
    if not census:
        return
    out.append("\n## 5. What is left, by identity band and by contig length\n")
    out.append("A survivor at `reference or near-reference` identity is a near-identical "
               "match to a named virus on a contig Kraken2 named something else. Kraken2 at "
               "confidence 0.1 is measured conservative on contigs "
               "(`results/public_health_view/`), so those are not well described as false "
               "calls, and the rate cannot be read without this stratification.\n")
    FAMILY = ("family-level or looser - the subject is a nearest neighbour, "
              "not an identification")
    for cmp_name, stages in census["comparators"].items():
        for stage, bands in stages.items():
            out.append(f"\n### comparator `{cmp_name}`, {stage.replace('_', ' ')}\n")
            out.append("| length | survivors | median nt | " +
                       "near-reference | divergent strain | same genus | family or looser | "
                       "below any band |")
            out.append("|---" * 8 + "|")
            for band, e in bands.items():
                b = e["identity_bands"]
                out.append(
                    f"| {band} | {e['survivors']} | {e['median_contig_nt']} | "
                    f"{b.get('reference or near-reference', 0)} | "
                    f"{b.get('divergent strain of the named taxon', 0)} | "
                    f"{b.get('same genus or thereabouts', 0)} | "
                    f"{b.get(FAMILY, 0)} | "
                    f"{b.get('below any band a name survives', 0)} |")


def section_control(out: list, contest: dict | None) -> None:
    """Arm A's control: the same rule with the viral clusters PUT BACK in the comparator.

    A control that cannot fail is not a control, and this is the one that shows the rule
    is capable of rejecting a genuine virus. It is read from the region-contest run rather
    than recomputed, because the contest is what produced it.
    """
    if not contest:
        return
    out.append("\n## 6. Arm A's control — the same rule against the UNFILTERED "
               "comparator\n")
    out.append(f"Comparator `{contest.get('cellular_index')}`, control "
               f"`{contest.get('control_cellular_index')}`. "
               + str(contest.get("what_the_control_arm_is_for", "")) + "\n")
    key = "overlap0.5_margin0"
    panel = contest.get("panel", {}).get(key, {})
    ctl = panel.get("uncontrolled_comparator")
    if not ctl:
        out.append("No control ladder in this run.\n")
        return
    inx = panel.get("in_index", {})
    out.append("| rung | before the contest | controlled comparator | UNFILTERED control |")
    out.append("|---|---|---|---|")
    for rung in sorted(ctl, key=lambda r: (r == "shuffled", r)):
        c, i = ctl[rung], inx.get(rung, {})
        out.append(
            f"| {rung} | {c['percent_before']} / {c['percent_before_RNA']} / "
            f"{c['percent_before_DNA']} | "
            f"{i.get('percent_after', '—')} / {i.get('percent_after_RNA', '—')} / "
            f"{i.get('percent_after_DNA', '—')} | "
            f"{c['percent_after']} / {c['percent_after_RNA']} / "
            f"{c['percent_after_DNA']} |")
    for arm in ("background_taxonomic", "background_rrna"):
        e = contest.get("arms", {}).get(arm, {}).get(key)
        if not e:
            continue
        u = e.get("uncontrolled_comparator") or {}
        out.append(f"\n`{arm}`: {e['asked']:,} asked, {pct(e['rate_before'])} before the "
                   f"contest, {pct(e['rate_after'])} with the controlled comparator, "
                   f"{pct(u.get('rate_after'))} with the unfiltered control.")
    out.append("")


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--run", action="append", default=[], metavar="COMPARATOR=PATH",
                    required=True)
    ap.add_argument("--positives", type=Path)
    ap.add_argument("--census", type=Path)
    ap.add_argument("--wide-contest", type=Path,
                    help="the region_contest run that carries arm A's control ladder")
    ap.add_argument("--out", type=Path, required=True)
    args = ap.parse_args()

    runs = {}
    for spec in args.run:
        name, _, path = spec.partition("=")
        runs[name] = json.loads(Path(path).read_text())
    positives = json.loads(args.positives.read_text()) if args.positives else None
    census = json.loads(args.census.read_text()) if args.census else None
    contest = (json.loads(args.wide_contest.read_text())
               if args.wide_contest else None)

    out = ["# Tables for `results/false_call_cut/`",
           "",
           "Generated by [`experiments/false_call_cut_tables.py`]"
           "(../../experiments/false_call_cut_tables.py) from the committed JSONs beside "
           "this file. Nothing here is typed.",
           ""]
    section_background(out, runs)
    section_ladder(out, runs)
    section_positives(out, runs, positives)
    section_holdout(out, runs)
    section_census(out, census)
    section_control(out, contest)
    out.append("")
    args.out.parent.mkdir(parents=True, exist_ok=True)
    args.out.write_text("\n".join(out))
    print(f"wrote {args.out}")


if __name__ == "__main__":
    main()
