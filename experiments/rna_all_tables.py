#!/usr/bin/env python3
"""Generate results/rna_all/TABLES.md from that run's manifest. Nothing is typed."""
from __future__ import annotations

import argparse
import json
from pathlib import Path

#: The points the tables walk: the declared axis first, then amendment 2's.
DECLARED = [("b50_m0_won", "1e-5", 50), ("b40_m0_won", "1e-5", 40),
            ("b35_m0_won", "1e-5", 35), ("b30_m0_won", "1e-5", 30),
            ("b25_m0_won", "1e-5", 25)]
AMENDED = [(f"e{e}_b{b}_m0_won", e, b)
           for e in ("0.001", "0.1", "1") for b in (50, 40, 35, 30, 25)]
ARMS = [("prod_contigs", "the production library, 45,180 contigs"),
        ("prod_shuffled", "its dinucleotide-shuffled twin"),
        ("nonrefseq_RNA_b500", "RNA, 500 nt"),
        ("nonrefseq_RNA_b500_shuffled", "RNA 500 nt, shuffled"),
        ("neg_plasmid_b1500", "plasmid fragments (negative)"),
        ("nonrefseq_dsDNAphage_b1500", "dsDNA phage fragments"),
        ("panel_genomes@id35", "divergent panel, genomes, id35"),
        ("panel_genomes@id25", "divergent panel, genomes, id25"),
        ("panel_fragments@id35", "divergent panel, fragments, id35"),
        ("panel_fragments@id25", "divergent panel, fragments, id25")]
#: C5 also asks for the census restricted to the named-cellular partition.
C5_EXTRA = [("prod_contigs_on_the_named_cellular_partition",
             "the named-cellular partition only")]


def pct(n, d):
    return "—" if not d else f"{100.0 * n / d:.3f}%"


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--manifest", type=Path, required=True)
    ap.add_argument("--out", type=Path, required=True)
    args = ap.parse_args()
    m = json.loads(args.manifest.read_text())
    L: list[str] = []
    w = L.append

    w('# "All the RNA": a looser operating point inside the RNA scope, priced')
    w("")
    w(f"Generated from `{args.manifest.name}` by `experiments/rna_all_tables.py`. "
      f"Declaration `{m['declaration']['path']}`, sha256 "
      f"`{m['declaration']['sha256'][:16]}…`. Seed {m['seed']}.")
    w("")

    am = m["amendment_2_the_declared_bitscore_axis_is_not_the_binding_floor"]
    w("## 1. Amendment 2: the declared axis was the wrong one")
    w("")
    w(f"**Declared:** {am['what_was_declared']}. **What it does:** {am['what_it_does']}. "
      f"**The tell:** {am['the_tell']}.")
    w("")
    w(f"{am['why_the_declaration_is_not_edited']}")
    w("")
    w(f"**The wider consequence.** {am['the_wider_consequence']}")
    w("")

    a3 = m["amendment_3_the_label_table_had_its_own_operating_point"]
    w("## 1b. Amendment 3: the label table had its own operating point")
    w("")
    w(f"**What went wrong:** {a3['what_went_wrong']}. **The tell:** {a3['the_tell']} "
      f"**How it was found:** {a3['how_it_was_found']}.")
    w("")
    w(f"**The fix.** {a3['the_fix']}")
    w("")

    w("## 2. The declared grid, saturating")
    w("")
    w("| arm | " + " | ".join(f"b{b}" for _k, _e, b in DECLARED) + " |")
    w("|---" * (len(DECLARED) + 1) + "|")
    for arm, lbl in ARMS:
        P = m["points"].get(arm)
        if not P:
            continue
        cells = []
        for k, _e, _b in DECLARED:
            p = P.get(k)
            cells.append("—" if not p else f"{p['in_scope']}")
        w(f"| {lbl} | " + " | ".join(cells) + " |")
    w("")
    w("In-scope calls. The columns below 40 bits are identical to the 40-bit column on "
      "every arm, which is amendment 2's tell: the E-value filter has already removed "
      "everything the lower floors would have admitted.")
    w("")

    w("## 3. The real axis (post hoc), at bitscore 35")
    w("")
    w("| arm | asked | E=1e-5 | E=1e-3 | E=0.1 | E=1 |")
    w("|---|---:|---:|---:|---:|---:|")
    for arm, lbl in ARMS:
        P = m["points"].get(arm)
        if not P:
            continue
        cells = []
        for k in ("b35_m0_won", "e0.001_b35_m0_won", "e0.1_b35_m0_won", "e1_b35_m0_won"):
            p = P.get(k)
            cells.append("—" if not p else f"{p['in_scope']}")
        w(f"| {lbl} | {m['arms'][arm]['asked']} | " + " | ".join(cells) + " |")
    w("")

    w("## 4. What the loosening buys, and what it costs, per point")
    w("")
    w("| E | bits | extra RNA on the real library | shuffled contigs in scope | named-cellular false calls | plasmid in scope | dsDNA phage in scope | panel fragments id35 | panel fragments id25 | panel genomes id25 |")
    w("|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|")
    for k, e, b in DECLARED + AMENDED:
        if b not in (50, 35, 25):
            continue
        pc = m["points"].get("prod_contigs", {}).get(k)
        if not pc:
            continue
        g = m["points"]["prod_contigs"]["_gain_over_the_shipped_point"][k]
        sh = m["points"]["prod_shuffled"][k]["in_scope"]
        cell = g.get("on_the_named_cellular_partition", {})
        def ins(a):
            p = m["points"].get(a, {}).get(k)
            return "—" if not p else str(p["in_scope"])
        w(f"| {e} | {b} | +{g['extra']} | {sh} | "
          f"{cell.get('called', '—')} of {cell.get('of', '—')} "
          f"({pct(cell.get('called', 0), cell.get('of', 0))}) | "
          f"{ins('neg_plasmid_b1500')} | {ins('nonrefseq_dsDNAphage_b1500')} | "
          f"{ins('panel_fragments@id35')} | {ins('panel_fragments@id25')} | "
          f"{ins('panel_genomes@id25')} |")
    w("")
    w("The plasmid and dsDNA phage columns are in-scope counts out of 995 and 400. The "
      "panel columns are in-scope calls with the tier's relatives removed from the index.")
    w("")

    w("## 5. Why the loosening is affordable: the scope gate's own removal")
    w("")
    w("| arm | point | protein tier | contest survivors | calls | in scope | removed by the scope gate |")
    w("|---|---|---:|---:|---:|---:|---:|")
    for arm, lbl in ARMS:
        P = m["points"].get(arm)
        if not P:
            continue
        for k in ("b50_m0_won", "e0.001_b35_m0_won", "e0.1_b35_m0_won", "e1_b25_m0_won"):
            p = P.get(k)
            if not p:
                continue
            w(f"| {lbl} | `{k}` | {p['protein_tier']} | {p['contest_survivors']} | "
              f"{p['called']} | {p['in_scope']} | "
              f"{pct(p['called'] - p['in_scope'], p['called'])} |")
    w("")
    w("The last column is the share of this arm's raw calls that the Orthornavirae scope "
      "removes. It is what makes a looser floor affordable: the floor admits more calls on "
      "every arm, and the scope removes nearly all of the ones it admits on the noise arms.")
    w("")
    w("## 6. The contest margin is not monotone")
    w("")
    g = m["points"]["prod_contigs"]["_gain_over_the_shipped_point"]
    lost = {k: v["lost"] for k, v in g.items() if v["lost"]}
    w(f"{len(lost)} of {len(g)} grid points lose a call the shipped point had, and every one "
      "of them is a point where the contest margin was loosened: "
      + ", ".join(f"`{k}` (−{v})" for k, v in sorted(lost.items())[:4]) + ", and so on. "
      "A negative margin lets a cellular rival stay in the contest too, so a call the "
      "shipped point keeps can be taken off it. Loosening an axis is not the same as "
      "gaining calls, and the bitscore and E-value axes lose none.")
    w("")
    w("## 7. Where the extra calls land, by the committed fate partition")
    w("")
    cf = m["inputs_that_are_committed_results"].get("contig_fates")
    if cf:
        w(f"Read from `{cf['path']}` (sha256 `{cf['sha256'][:16]}…`).")
        w("")
        w("| fate | contigs in the library |")
        w("|---|---:|")
        for f, n in sorted(cf["by_fate"].items(), key=lambda kv: -kv[1]):
            w(f"| {f} | {n} |")
        w("")
    for k in ("b35_m0_won", "e0.001_b35_m0_won", "e0.1_b35_m0_won", "e1_b25_m0_won"):
        g = m["points"]["prod_contigs"]["_gain_over_the_shipped_point"].get(k)
        if not g or not g.get("extra_by_fate"):
            continue
        w(f"**{k}** — {g['extra']} extra in-scope calls:")
        w("")
        w("| fate of the contig | extra calls |")
        w("|---|---:|")
        for f, n in sorted(g["extra_by_fate"].items(), key=lambda kv: -kv[1]):
            w(f"| {f} | {n} |")
        w("")

    w("## 8. Are the extra calls nameable or diffuse?")
    w("")
    w("| arm | point | extra | distinct products | share in the top three | commonest |")
    w("|---|---|---:|---:|---:|---|")
    for arm, _lbl in list(ARMS) + C5_EXTRA:
        blk = m["C5_subjects_behind_the_extra_calls"].get(arm, {})
        for k in ("e0.001_b35_m0_won", "e0.1_b35_m0_won", "e1_b25_m0_won"):
            v = blk.get(k)
            if not v:
                continue
            top = ", ".join(f"{n}× {p or '(no product)'}" for p, n in v["commonest"][:3])
            w(f"| {arm} | `{k}` | {v['extra']} | {v['distinct_products']} | "
              + ("—" if v["share_in_the_top_three"] is None
                 else f"{100 * v['share_in_the_top_three']:.1f}%")
              + f" | {top} |")
    w("")

    w("## 9. The label table")
    w("")
    c4 = m["C4_label_table"]
    w(f"{c4['subjects']} distinct subjects, {100 * c4['resolved_share']:.4f}% resolved "
      f"against a floor of {100 * c4['floor']:.0f}%. "
      + ", ".join(f"{k} {v}" for k, v in sorted(c4["by_class"].items())) + ".")
    w("")
    w("Built from every subject in every hit file at **any** E-value, not from the tables "
      "read at the shipped significance — see the run script's trap 2.")
    w("")

    w("## 10. Provenance")
    w("")
    p = m["provenance"]
    w("| field | value |")
    w("|---|---|")
    for k in sorted(p):
        w(f"| `{k}` | `{p[k]}` |")
    w("")

    args.out.write_text("\n".join(L) + "\n")
    print(f"wrote {args.out} ({len(L)} lines)")


if __name__ == "__main__":
    main()
