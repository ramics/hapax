#!/usr/bin/env python3
"""Generate every table in results/bench_matched/ and results/viral_calls/ from the JSON.

WHY A GENERATOR. A number typed into a table is a number without provenance, and this repo
has had to withdraw claims whose prose drifted from its outputs. So the report's prose is
hand-written and every table in it is this script's output, read out of the committed
manifests and nothing else.
"""
from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))

import provenance

RUNGS = ["r00", "r05", "r10", "r20", "r30", "r40", "r50", "r60", "r70", "shuffled"]
#: How each column in the tables below is labelled, and what operating point it is.
LABELS = {
    "hapax_production": "hapax, reported viral calls (bitscore 50, no coverage floor)",
    "protein_tier_heldout": "the same, with the ladder genomes' proteins held out of the index",
    "genomad": "geNomad 1.9, reduced 42,098-marker set",
    "jaeger_relaxed": "Jaeger 1.26.5, --fsize 500 --stride 400 --min-len 500",
    "jaeger_defaults": "Jaeger 1.26.5, defaults (--fsize 2048)",
    "virsorter2": "VirSorter2 2.2.2, all five groups, --min-score 0.5",
}


def pct(v):
    return "—" if v is None else f"{v:.1f}%"


def num(v, fmt="{:.1f}%"):
    """A formatted number, or an em dash. Absent is not zero."""
    return "—" if v is None else fmt.format(v)


def ladder_table(ms: dict) -> list[str]:
    rows = {}
    prod = next(p for p in ms["hapax_sweep"] if p["is_production_point"])
    rows["hapax_production"] = prod["ladder"]
    for tool, entry in ms["competitors"].items():
        if "ladder" in entry:
            rows[tool] = entry["ladder"]
    out = ["| run | " + " | ".join(RUNGS) + " |",
           "|---|" + "---:|" * len(RUNGS)]
    for key in ["hapax_production", "protein_tier_heldout", "genomad", "jaeger_relaxed",
                "jaeger_defaults", "virsorter2"]:
        if key not in rows:
            continue
        cells = [pct(rows[key].get(r, {}).get("percent")) for r in RUNGS]
        out.append(f"| {LABELS.get(key, key)} | " + " | ".join(cells) + " |")
    out += ["", "Split by the panel's nucleic-acid type — **9 RNA genomes and 3 DNA** "
                "(`experiments/panel_genomes.json`), so the aggregate above weights each "
                "tool by how well this panel matches its training. Reported, not corrected "
                "for: reweighting would invent a composition nobody measured.", "",
            "| run | type | " + " | ".join(RUNGS) + " |",
            "|---|---|" + "---:|" * len(RUNGS)]
    for key in ["hapax_production", "protein_tier_heldout", "genomad", "jaeger_relaxed",
                "jaeger_defaults", "virsorter2"]:
        if key not in rows:
            continue
        for t in ("RNA", "DNA"):
            cells = [pct(rows[key].get(r, {}).get(f"percent_{t}")) for r in RUNGS]
            out.append(f"| {LABELS.get(key, key)} | {t} | " + " | ".join(cells) + " |")
    return out


def identity_table(ms: dict) -> list[str]:
    ri = ms["realised_identity_per_rung"]
    if ri.get("state"):
        return [f"_{ri['state']}_"]
    out = ["| rung | median amino-acid identity achieved | min | max | rung sequences with "
           "any hit to their own proteins |",
           "|---|---:|---:|---:|---:|"]
    for r in RUNGS:
        e = ri.get(r)
        if not e:
            continue
        cells = [num(e.get("median_aa_identity_percent")), num(e.get("min")),
                 num(e.get("max")), f"{e['sequences_with_any_hit']} of 60"]
        out.append(f"| {r} | " + " | ".join(cells) + " |")
    return out


def background_table(ms: dict, arms: dict) -> list[str]:
    prod = next(p for p in ms["hapax_sweep"] if p["is_production_point"])
    out = ["| run | arm | asked | calls | rate | of what it was willing to score |",
           "|---|---|---:|---:|---:|---:|"]
    for arm in ("background_rrna", "background_taxonomic"):
        e = prod.get(arm)
        if e:
            out.append(f"| {LABELS['hapax_production']} | `{arm}` | {e['asked']:,} | "
                       f"{e['called']:,} | {100 * e['rate']:.2f}% | all of it |")
    for tool, entry in ms["competitors"].items():
        for arm, e in sorted(entry.items()):
            if not arm.startswith("background"):
                continue
            scored = e.get("scored")
            over = e.get("rate_over_scored")
            out.append(
                f"| {LABELS.get(tool, tool)} | `{arm}` | {e['asked']:,} | {e['called']:,} | "
                f"{100 * e['rate']:.2f}% | "
                + ("all of it |" if scored == "all" else
                   f"{100 * over:.2f}% of {scored:,} |" if over is not None else "— |"))
    return out


def match_table(ms: dict) -> list[str]:
    out = ["| competitor and arm | its false-call rate | the hapax point that matches it | "
           "hapax's rate there | hapax r20 | hapax r30 | hapax r40 | the competitor's r20 / "
           "r30 / r40 |",
           "|---|---:|---|---:|---:|---:|---:|---|"]
    for key, m in sorted(ms["matched_specificity"].items()):
        tool, arm = key.split("|", 1)
        if "hapax_point" not in m:
            why = ("**no shared denominator — match declined**"
                   if "not one of the arms" in m.get("state", "")
                   else "**no point on the grid reaches it**")
            out.append(f"| {tool} on `{arm}` | {100 * m['competitor_rate']:.2f}% | "
                       f"{why} | — | — | — | — | — |")
            continue
        p, lad, comp = m["hapax_point"], m["hapax_ladder_there"], m["competitor_ladder"]
        out.append(
            f"| {tool} on `{arm}` | {100 * m['competitor_rate']:.2f}% | "
            f"bitscore {p['bitscore']:.0f}, coverage {p['coverage']:.1f} | "
            f"{100 * m['hapax_rate_there']:.2f}% | "
            + " | ".join(pct(lad.get(r, {}).get("percent")) for r in ("r20", "r30", "r40"))
            + " | "
            + " / ".join(pct((comp or {}).get(r, {}).get("percent"))
                         for r in ("r20", "r30", "r40")) + " |")
    return out


def sweep_table(ms: dict) -> list[str]:
    out = ["| coverage floor | `background_rrna` | `background_taxonomic` | r20 | r30 | "
           "r40 | r50 |", "|---:|---:|---:|---:|---:|---:|---:|"]
    for p in ms["hapax_sweep"]:
        if p["bitscore"] != 50.0:
            continue
        out.append(
            f"| {p['coverage']:.1f}{' (production)' if p['is_production_point'] else ''} | "
            f"{100 * p['background_rrna']['rate']:.2f}% | "
            f"{100 * p['background_taxonomic']['rate']:.2f}% | "
            + " | ".join(pct(p["ladder"].get(r, {}).get("percent"))
                         for r in ("r20", "r30", "r40", "r50")) + " |")
    return out


def arms_table(arms: dict) -> list[str]:
    out = ["| arm | contigs asked | reported viral, before | reported viral, after | "
           "of those, hidden by the one-row-per-contig rule | median identity | median "
           "coverage |", "|---|---:|---:|---:|---:|---:|---:|"]
    for arm in ("all", "identified", "pile_redefined", "ge1500", "short1500",
                "background_rrna", "background_taxonomic"):
        e = arms["arms"].get(arm)
        if not e:
            continue
        cells = [f"{e['asked']:,}", str(e["reported_viral_before"]),
                 f"**{e['reported_viral_after']:,}**",
                 f"{e['hidden_by_max_bitscore']:,}",
                 num(e["identity_median"]),
                 num(e["coverage_median"], "{:.4f}")]
        out.append(f"| `{arm}` | " + " | ".join(cells) + " |")
    return out


def band_table(arms: dict) -> list[str]:
    bands = arms["arms"]["all"]["by_band"]
    order = ["reference or near-reference",
             "divergent strain of the named taxon",
             "same genus or thereabouts",
             "family-level or looser - the subject is a nearest neighbour, not an "
             "identification",
             "below any band a name survives"]
    out = ["| band (SPEC 5.1) | contigs |", "|---|---:|"]
    for b in order:
        if b in bands:
            out.append(f"| {b} | {bands[b]:,} |")
    for b in sorted(set(bands) - set(order)):
        out.append(f"| {b} | {bands[b]:,} |")
    return out


def share_table(share: dict, controlled: dict | None) -> list[str]:
    """Both passes in one table, because the uncontrolled number alone is unreadable.

    Swiss-Prot is 3.14% viral by entry and on the ladder 100% of its significant rows hit
    one of those entries, so the uncontrolled share reads ~0.5 on a genuine virus for the
    wrong reason. The control removes exactly that, and the pair of columns is the only
    form in which either number says anything.
    """
    out = ["| arm | cellular index | contigs with a significant hit to either index | "
           "with a share | share quartiles | share > 0.9 | share < 0.1 | viral only, no "
           "cellular hit |",
           "|---|---|---:|---:|---|---:|---:|---:|"]
    passes = [("`sprot`, as declared", share)]
    if controlled:
        passes.append(("`sprot_nonviral`, **control**", controlled))
    arms = list(share["arms"])
    for arm in arms:
        for label, src in passes:
            e = src["arms"].get(arm)
            if not e:
                out.append(f"| `{arm}` | {label} | — | — | — | — | — | — |")
                continue
            q = e["share_quartiles"]
            out.append(
                f"| `{arm}` | {label} | {e['contigs_with_any_significant_hit']:,} | "
                f"{e['contigs_with_a_share']:,} | "
                f"{'—' if not q else ' / '.join(f'{x:.3f}' for x in q)} | "
                f"{e['share_above_0.9']:,} | {e['share_below_0.1']:,} | "
                f"{e['viral_only_no_cellular_hit']:,} |")
    return out


def split_table(arms: dict) -> list[str]:
    s = arms["background_taxonomic_split"]
    if s.get("state") != "measured":
        return [f"_{s['state']}_"]
    return [
        "| | the protein route calls it viral | the protein route is silent |",
        "|---|---:|---:|",
        f"| **Kraken2 places it inside Viruses** | {s['kraken2_viral_and_protein_viral']:,}"
        f" | {s['kraken2_viral_and_protein_silent']:,} |",
        f"| **Kraken2 places it outside Viruses** | "
        f"{s['kraken2_cellular_and_protein_viral']:,} | "
        f"{s['kraken2_cellular_and_protein_silent']:,} |",
        "",
        f"False-call rate on the contigs Kraken2 placed outside Viruses: "
        f"**{100 * s['false_call_rate_on_kraken2_cellular']:.1f}%**, over "
        f"{s['viral_taxids_in_taxonomy']:,} viral taxids.",
    ]


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--matched", type=Path, required=True)
    ap.add_argument("--arms", type=Path, required=True)
    ap.add_argument("--share", type=Path, default=None)
    ap.add_argument("--share-controlled", type=Path, default=None,
                    help="The same field with the cellular index's own viral entries "
                         "removed. Without it the share column is a bias statement with no "
                         "control, and the table says so rather than omitting the row.")
    ap.add_argument("--out", type=Path, required=True)
    ap.add_argument("--out-calls", type=Path, default=None,
                    help="Where to write the subset of tables that are about the call list "
                         "rather than the comparison. The two reports read the same JSON; "
                         "splitting the file is so that neither report has to carry a table "
                         "typed by hand, which is what the generator exists to prevent.")
    args = ap.parse_args()

    ms = json.loads(args.matched.read_text())
    arms = json.loads(args.arms.read_text())
    share = json.loads(args.share.read_text()) if args.share else None
    controlled = (json.loads(args.share_controlled.read_text())
                  if args.share_controlled else None)

    sections = [
        ("1. What the run reports, per arm, before and after", arms_table(arms)),
        ("2. The distance the calls sit at", band_table(arms)),
        ("3. False-call rate on real non-viral sequence from the same water",
         background_table(ms, arms)),
        ("4. The Kraken2 arm, split by lineage", split_table(arms)),
        ("5. The divergence ladder, every tool, nine rungs", ladder_table(ms)),
        ("6. What each rung's substitution rate achieved in amino-acid identity",
         identity_table(ms)),
        ("7. Matched specificity: hapax read at each competitor's own false-call rate",
         match_table(ms)),
        ("8. hapax's own sweep at bitscore 50", sweep_table(ms)),
    ]
    if share:
        sections.append(("9. The viral share of the explained sequence",
                         share_table(share, controlled)))

    def render(sel):
        lines = ["# Generated tables", "",
                 "Every table here is written by `experiments/bench_matched_tables.py` from "
                 "the committed manifests. Nothing in it is typed.", ""]
        for i, (title, body) in enumerate(sections, start=1):
            if sel is not None and i not in sel:
                continue
            lines += [f"## {title}", "", *body, ""]
        lines += ["---", "",
                  "```json", json.dumps({"generator": provenance.provenance(__file__),
                                         "matched": str(args.matched),
                                         "arms": str(args.arms),
                                         "share": str(args.share) if args.share else None,
                                         "share_controlled": (str(args.share_controlled)
                                                              if args.share_controlled
                                                              else None)},
                                        indent=2, sort_keys=True), "```", ""]
        return "\n".join(lines)

    args.out.write_text(render(None))
    print(f"wrote {args.out}")
    if args.out_calls:
        # 1, 2, 4 and 9 are the call list's own census; 3 and 5-8 are the comparison.
        args.out_calls.write_text(render({1, 2, 4, 9}))
        print(f"wrote {args.out_calls}")


if __name__ == "__main__":
    main()
