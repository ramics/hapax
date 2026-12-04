#!/usr/bin/env python3
"""Every table in `results/dna_arm/` , generated from the run's own JSON.

WHY THIS FILE EXISTS. The repo's convention, and the reason for it: a number typed into a
table is a number without provenance, and this repo has had to withdraw claims whose prose
drifted from its outputs. So `results/dna_arm/REPORT.md` holds prose and points at
`TABLES.md`, and `TABLES.md` is only ever written by this script.

THE ONE RULE EVERY TABLE HERE OBEYS. A retention figure is printed beside its shuffled null
and its background false-call rate at the SAME setting. This arm deliberately runs tools
past their defaults, and a tool at `--min-score 0` reaches 100% retention by calling
everything, so a sensitivity column alone is unreadable. Where a setting has no background
arm the cell says so rather than being left blank.
"""
from __future__ import annotations

import argparse
import json
from pathlib import Path


def pct(v):
    return "—" if v is None else f"{v:.1f}%"


def rate(entry):
    """A false-call rate with both denominators, or an explicit absence."""
    if not entry:
        return "*not run*"
    s = f"{100 * entry['rate']:.2f}%"
    if entry["scored"] != "all":
        s += f" *(scored {entry['scored']})*"
    return s


def ladder_row(name: str, lad: dict, bg, rungs, not_asked=()) -> str:
    """One run's row. A rung the tool was never handed reads `n/a`, never 0.0%.

    WHY: VirSorter2 gets a three-rung subset for cost (declaration amendment 1), and the
    first version of this table printed 0.0% for the three rungs it never saw - a decay
    curve that collapsed to zero either side of the operating point, which is the shape of
    a tool that fails, not of a tool that was not asked. Same rule as `--order` raising on
    an absent run: an absent cell and a cell of zeros are not the same thing.
    """
    cells = []
    for r in rungs:
        c = lad.get(r)
        if r in not_asked:
            cells.append("n/a")
        else:
            cells.append("—" if c is None else pct(c["percent"]))
    sh = lad.get("shuffled")
    return (f"| {name} | " + " | ".join(cells) + " | "
            + ("—" if sh is None else pct(sh["percent"])) + " | " + rate(bg) + " |")


def split_row(name: str, lad: dict, rung: str, bg, not_asked=()) -> str:
    if rung in not_asked:
        return f"| {name} | n/a | n/a | n/a | n/a | n/a | {rate(bg)} |"
    c = lad.get(rung) or {}
    sh = lad.get("shuffled") or {}
    return (f"| {name} | {pct(c.get('percent'))} | {pct(c.get('percent_DNA'))} | "
            f"{pct(c.get('percent_RNA'))} | {pct(sh.get('percent_DNA'))} | "
            f"{pct(sh.get('percent_RNA'))} | {rate(bg)} |")


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--result", type=Path, required=True)
    ap.add_argument("--out", type=Path, required=True)
    ap.add_argument("--order", default="", help="comma-separated run labels, in table order")
    args = ap.parse_args()
    res = json.loads(args.result.read_text())
    runs = res["runs"]
    order = [o for o in args.order.split(",") if o] or sorted(runs)
    missing = [o for o in order if o not in runs]
    if missing:
        raise SystemExit(f"--order names runs that are not in {args.result}: {missing}. An "
                         f"absent row and a row of zeros are not the same thing.")
    rungs = [k for k in ("r00", "r05", "r10", "r20", "r30", "r40") if
             any(k in r.get("ladder", {}) for r in runs.values())]

    L = []
    L.append("# `results/dna_arm/` — generated tables\n")
    L.append(f"Written by `experiments/dna_arm_tables.py` from "
             f"`{args.result.name}`. Nothing here is typed.\n")
    L.append(f"Declaration `experiments/dna_arm.json` sha256 "
             f"`{res['declaration_sha256'][:16]}…`, panel `experiments/dna_panel.json` "
             f"sha256 `{res['panel_sha256'][:16]}…`.\n")
    up = res.get("declaration_sha256_in_upstream_manifests") or {}
    stale = {k: v for k, v in up.items()
             if v and v != res["declaration_sha256"]}
    if stale:
        # The declaration is amended, never edited, so its hash moves. An earlier stage's
        # manifest therefore holds the hash as it was when that stage ran, and printing
        # only the current one would read as though every arm had been run against this
        # version of the declaration.
        L.append("The declaration has been amended since the earlier stages ran, so their "
                 "manifests hold an earlier hash: "
                 + ", ".join(f"`{k}` `{v[:16]}…`" for k, v in sorted(stale.items()))
                 + ". The amendments are dated in the declaration; each says what it "
                   "corrects and what it cost.\n")

    p = res["panel"]
    L.append(f"\n## 1. The panel\n")
    L.append(f"{p['genomes']} genomes, {p['DNA']} DNA and {p['RNA']} RNA, "
             f"{p['ladder_rows']} ladder rows including the shuffled null.\n")

    L.append("\n## 2. The rung axis, as realised amino-acid identity\n")
    L.append("| rung | median aa identity achieved | sequences with any hit to their own "
             "proteins |\n|---|---:|---:|")
    for k, v in res["realised_identity"].items():
        if k == "shuffled":
            continue
        L.append(f"| {k} | {pct(v.get('median_aa_identity_percent'))} | "
                 f"{v['sequences_with_any_hit']} |")

    L.append("\n## 3. Retention down the ladder, with the null and the false-call rate\n")
    L.append("Every row is one tool at one setting. The last two columns are the same "
             "setting's shuffled null and its rate on 2,000 real Kraken2-named contigs — "
             "an upper bound by name, not a false-call rate.\n")
    L.append("| run | " + " | ".join(rungs) + " | shuffled | background |")
    L.append("|---|" + "---:|" * (len(rungs) + 2))
    for o in order:
        L.append(ladder_row(o, runs[o].get("ladder", {}), runs[o].get("background"), rungs,
                           runs[o].get("rungs_not_asked", ())))

    L.append("\n## 4. The split at r20, the declared operating point\n")
    L.append("The column that matters: `results/bench_matched/` found the aggregate hid a "
             "one-sided split, and its DNA side was three genomes.\n")
    L.append("| run | r20 all | r20 DNA | r20 RNA | shuffled DNA | shuffled RNA | "
             "background |")
    L.append("|---|---:|---:|---:|---:|---:|---:|")
    for o in order:
        L.append(split_row(o, runs[o].get("ladder", {}), "r20", runs[o].get("background"),
                          runs[o].get("rungs_not_asked", ())))

    L.append("\n## 5. Which genome each run loses at r20\n")
    accs = sorted({a for r in runs.values() for a in r.get("per_genome_r20", {})},
                  key=lambda a: next(r["per_genome_r20"][a]["length_nt"]
                                     for r in runs.values() if a in r.get("per_genome_r20", {})))
    if accs:
        any_run = next(r for r in runs.values() if r.get("per_genome_r20"))
        L.append("| genome | type | family | nt | "
                 + " | ".join(o for o in order if runs[o].get("per_genome_r20")) + " |")
        L.append("|---|---|---|---:|" + "---:|" * sum(
            1 for o in order if runs[o].get("per_genome_r20")))
        for a in accs:
            m = any_run["per_genome_r20"].get(a) or next(
                r["per_genome_r20"][a] for r in runs.values() if a in r.get("per_genome_r20", {}))
            cells = [pct((runs[o]["per_genome_r20"].get(a) or {}).get("percent"))
                     for o in order if runs[o].get("per_genome_r20")]
            L.append(f"| {m['name'][:34]} | {m['type']} | {m['family'] or '*none declared*'} "
                     f"| {m['length_nt']:,} | " + " | ".join(cells) + " |")

    if "index_coverage" in res:
        L.append("\n## 6. What the index holds for each genome\n")
        L.append("`median_best_other_pident` is the per-genome median, over that genome's "
                 "proteins, of the best identity to an index protein that is NOT a byte copy "
                 "of it — the retention a self-removed index could possibly deliver. A "
                 "per-genome median, not a maximum: a genome's own genes differ by a median "
                 "17.4 points (SPEC §2.2) and a maximum reads the most conserved gene and "
                 "calls it the genome's distance.\n")
        L.append("| genome | type | family | proteins | verbatim in index | with any other "
                 "relative | median best other % | distinct subjects |")
        L.append("|---|---|---|---:|---:|---:|---:|---:|")
        for a, c in sorted(res["index_coverage"].items(),
                           key=lambda kv: (kv[1]["type"], -(kv[1]["median_best_other_pident"] or 0))):
            L.append(f"| {c['name'][:34]} | {c['type']} | {c['family'] or '*none*'} | "
                     f"{c['proteins']} | {c['proteins_in_index_verbatim']} | "
                     f"{c['proteins_with_any_other_relative']} | "
                     f"{pct(c['median_best_other_pident'])} | "
                     f"{c['distinct_index_subjects']} |")

    if res.get("genomad_gene_census_r00"):
        L.append("\n## 7. geNomad's gene tables at r00, one per marker set\n")
    for set_label, census in sorted((res.get("genomad_gene_census_r00") or {}).items()):
        L.append(f"\n### 7.{set_label}. geNomad's own gene table at r00, "
                 f"{set_label} marker set\n")
        L.append("A retention curve cannot tell three failures apart — no genes called, "
                 "genes with no markers, or markers and the filters discarded the sequence. "
                 "This is read at r00, where a failure is a property of the tool and not of "
                 "the ladder. Sorted by markers, so the genomes it has least to work with "
                 "come first. The two marker sets differ enormously, so each "
                 "census is labelled with the set it was read on.\n")
        L.append("| genome | type | nt | genes | with a marker | with a virus hallmark | "
                 "uscg |")
        L.append("|---|---|---:|---:|---:|---:|---:|")
        for acc, c in sorted(census.items(),
                             key=lambda kv: (kv[1].get("with_marker") or 0,
                                             kv[1].get("genes") or 0)):
            L.append(f"| {str(c.get('name', acc))[:34]} | {c.get('type', '?')} | "
                     f"{(c.get('length_nt') or 0):,} | {c.get('genes')} | "
                     f"{c.get('with_marker')} | {c.get('virus_hallmark')} | "
                     f"{c.get('uscg')} |")

    cues = res.get("genome_level_cues")
    if cues:
        L.append("\n## 8. The genome-level cue, at each rung it was read at\n")
        L.append("`best` is the production rule: one HSP at or above the floor. "
                 "`subjects2` needs two or more DISTINCT index proteins. `coverage` needs "
                 "the union of HSP query intervals to cover at least 5% of the sequence. "
                 "The shuffled null is of the SAME rule, because a rule that lowers its "
                 "floor and keeps its retention has only moved the threshold.\n")
        for rung in sorted(cues):
            L.append(f"\n**At {rung}, on the full index.**\n")
            L.append("| rule | floor | retained | DNA | RNA | shuffled |")
            L.append("|---|---:|---:|---:|---:|---:|")
            for row in sorted(cues[rung], key=lambda r: (r["floor_bitscore"], r["rule"])):
                L.append(f"| {row['rule']} | {row['floor_bitscore']:.0f} | "
                         f"{pct(row[f'{rung}_percent'])} | "
                         f"{pct(row[f'{rung}_percent_DNA'])} | "
                         f"{pct(row[f'{rung}_percent_RNA'])} | "
                         f"{pct(row['shuffled_percent'])} |")

    args.out.parent.mkdir(parents=True, exist_ok=True)
    args.out.write_text("\n".join(L) + "\n")
    print(f"{args.out}: {len(L)} lines, {len(order)} runs")


if __name__ == "__main__":
    main()
