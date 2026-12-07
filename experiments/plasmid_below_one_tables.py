#!/usr/bin/env python3
"""Generate results/plasmid_below_one/TABLES.md from the run manifest.

A figure or a table typed by hand is a number without provenance, and this repo has had to
withdraw claims whose prose drifted from its outputs. Everything here is read out of
`plasmid_below_one_s1.json`; nothing is recomputed and nothing is typed.
"""
from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))

import provenance

NEG = "neg_plasmid_b1500"
DSDNA = "nonrefseq_dsDNAphage_b1500"
RNA = "nonrefseq_RNA"
WHOLE = "timesplit_whole"


def pct(x, nd=2):
    return "—" if x is None else f"{100 * x:.{nd}f}%"


def op(o, field="pos_recall"):
    return "unreachable" if not o else pct(o[field])


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--result", type=Path, required=True)
    ap.add_argument("--out", type=Path, required=True)
    a = ap.parse_args()
    d = json.loads(a.result.read_text())
    L = []
    w = L.append

    w("# plasmid_below_one — tables")
    w("")
    w(f"Generated from `{provenance.rel(a.result)}` by "
      f"`experiments/plasmid_below_one_tables.py`. Seed {d['seed']}. "
      f"Declaration `{d['declaration']['path']}` sha256 "
      f"`{d['declaration']['sha256'][:16]}…`.")
    w("")

    # --- 1. the arms, their ceilings and their leak
    w("## 1. The arms, what the cascade does to each, and the ceiling that follows")
    w("")
    w("`protein tier` is the share of an arm on which any viral HSP reaches the operating "
      "bitscore. It is a hard ceiling on every curve below: the cascade can only remove "
      "calls, so no threshold, rule or classifier can lift an arm above it.")
    w("")
    w("| arm | asked | protein tier | contest | after witness | after gate | rate | "
      "≥95% id over ≥50 aa | ceiling |")
    w("|---|---:|---:|---:|---:|---:|---:|---:|---:|")
    for arm, v in d["arms"].items():
        lc = v["near_exact_leak_census"]
        w(f"| `{arm}` | {v['asked']} | {v['protein_tier']} | {v['contest_survivors']} | "
          f"{v['after_the_witness']} | {v['after_the_gate']} | "
          f"{pct(v['rate_after_the_gate'])} | {pct(lc['share'])} | "
          f"{pct(lc['the_ceiling_this_puts_on_the_curve'])} |")
    w("")

    # --- 2. arm R
    R = d["arm_R_the_reference_curve"]
    w("## 2. Arm R — the curve the shipped cascade already has")
    w("")
    w(f"Negative denominators: {R['denominators']['negative_as_labelled']} as labelled, "
      f"{R['denominators']['negative_clean_tier']} on the adjudicable tier of "
      f"`results/plasmid_ambiguity/`. Every rate below is on both.")
    w("")
    for parm, b in R["by_positive_arm"].items():
        w(f"### Positives: `{parm}` ({b['asked']} asked, {b['called']} called)")
        w("")
        w("| score | AUROC | AUROC clean tier | bootstrap 2.5–97.5% | at <1%: thr / "
          "plasmid / clean / recall | at <0.6%: thr / plasmid / clean / recall |")
        w("|---|---:|---:|---:|---|---|")
        for k, v in b["by_score"].items():
            ci = v["auroc_bootstrap_as_labelled"]
            cells = []
            for pt in ("at_1pct", "at_0.6pct"):
                o = v[pt]
                cells.append("unreachable" if not o else
                             f"{o['threshold']} / {pct(o['neg_rate'])} / "
                             f"{pct(o['clean_tier']['rate'])} / **{pct(o['pos_recall'])}**")
            w(f"| `{k}` | {v['auroc_as_labelled']:.4f} | {v['auroc_clean_tier']:.4f} | "
              f"{ci['p2.5']:.4f}–{ci['p97.5']:.4f} | {cells[0]} | {cells[1]} |")
        sp = b["by_score"]["R1_bits"]["shipped_point"]
        w("")
        w(f"Shipped point: plasmid {pct(sp['neg_rate'])} ({sp['neg_called']}), clean tier "
          f"{pct(sp['neg_clean_rate'])}, recall {pct(sp['pos_recall'])} "
          f"({sp['pos_called']}).")
        w("")

    # --- 3. arm T
    T = d.get("arm_T_the_comparator_plane")
    if T:
        w("## 3. Arm T — every tool on one plane, and geNomad's rule ablated")
        w("")
        if "virsorter2_note" in T:
            w(T["virsorter2_note"])
            w("")
        nanc = T.get("virsorter2_nan_census")
        if nanc:
            w("VirSorter2 also writes `max_score = nan` into its own call table: "
              + ", ".join(f"{v['rows_with_a_nan_max_score']} of its rows on `{a}`"
                          for a, v in nanc.items())
              + ". They are scored at +inf because the tool wrote them into the table it "
                "calls from, which means its `at <1%` row below is **the unscored rows "
                "themselves and not a threshold anyone can set**. Read it as: VirSorter2 "
                "cannot be placed below 1% on this unit.")
            w("")
        w("| tool | arm | asked | answered | AUROC | clean tier | at <1% recall | "
          "at <0.6% recall |")
        w("|---|---|---:|---:|---:|---:|---:|---:|")
        for tool, blk in T["tools"].items():
            if "refused" in blk:
                w(f"| `{tool}` | — | — | — | — | — | {blk['refused']} | |")
                continue
            for parm, x in blk["by_positive_arm"].items():
                w(f"| `{tool}` | `{parm}` | {x['asked']} | {x['answered']} | "
                  f"{x['auroc_as_labelled']:.4f} | {x['auroc_clean_tier']:.4f} | "
                  f"{op(x['at_1pct'])} | {op(x['at_0.6pct'])} |")
        w("")
        w("### The tools' own calls, at their own presets")
        w("")
        w("| tool / arm | asked | answered | called | rate | called at score ≥0.5 | "
          "rate there |")
        w("|---|---:|---:|---:|---:|---:|---:|")
        for k, v in T["own_calls_at_their_own_preset"].items():
            w(f"| `{k}` | {v['asked']} | {v['answered']} | {v['called']} | "
              f"{pct(v['rate'])} | {v.get('called_at_max_score_>=0.5', '—')} | "
              f"{pct(v.get('rate_at_max_score_>=0.5'))} |")
        w("")
        # the ROC plane, read at one set of false-call rates
        w("### The plane, read at one column of false-call rates")
        w("")
        rates = [0.005, 0.006, 0.01, 0.02, 0.03, 0.05, 0.0754, 0.1075, 0.20, 0.38]
        curves = {}
        Rb = R["by_positive_arm"].get(DSDNA, {})
        for name, ck in (("hapax R1_bits", "roc_R1"), ("hapax R4_contest_margin", "roc_R4")):
            if ck in Rb:
                curves[name] = Rb[ck]
        for tool, blk in T["tools"].items():
            x = blk.get("by_positive_arm", {}).get(DSDNA)
            if x and "roc" in x:
                curves[tool] = x["roc"]
        w("| plasmid rate | " + " | ".join(f"`{k}`" for k in curves) + " |")
        w("|---|" + "---:|" * len(curves))
        for f in rates:
            cells = []
            for k, c in curves.items():
                best = max([p.get("pos_recall", 0.0) for p in c
                            if p.get("neg_rate", 0.0) <= f] or [0.0])
                cells.append(pct(best))
            w(f"| {pct(f)} | " + " | ".join(cells) + " |")
        w("")
        w("Highest recall each curve reaches at any threshold: "
          + ", ".join(f"`{k}` {pct(max(p.get('pos_recall', 0.0) for p in c))}"
                      for k, c in curves.items()) + ".")
        w("")

    # --- 4. arm O
    O = d.get("arm_O_the_oracle_ceiling")
    if O:
        w("## 4. Arm O — the oracle ceiling, which is not a shippable rule")
        w("")
        w(O["what_it_is"])
        w("")
        w("| rule | plasmid after | clean tier after | removed | phage fragment calls "
          "lost | RNA calls lost | whole-genome calls lost |")
        w("|---|---:|---:|---:|---:|---:|---:|")
        for k, v in O["by_rule"].items():
            n, p, r = v.get(NEG), v.get(DSDNA), v.get(RNA)
            wg = v.get(WHOLE)
            w(f"| `{k}` | {pct(n['rate_after'])} | {pct(n['clean_rate_after'])} | "
              f"{n['removed']} | {p['removed']} of {p['removed'] + p['called_after']} | "
              f"{r['removed'] if r else '—'} | "
              + (f"{wg['removed']} of {wg['removed'] + wg['called_after']}" if wg else "—")
              + " |")
        w("")
        w("### C4, the positive census: what the oracle actually read")
        w("")
        w("| arm | calls | calls with a resolved marker | genes on those calls | "
          "genes whose marker resolved |")
        w("|---|---:|---:|---:|---:|")
        for arm, v in O["positive_census_C4"].items():
            w(f"| `{arm}` | {v['calls']} | {v['calls_with_a_RESOLVED_marker_gene']} | "
              f"{v['genes_on_those_calls']} | {v['genes_whose_marker_resolved']} |")
        w("")
        w("### The marker classes on each arm's calls")
        w("")
        klasses = sorted({k for v in O["positive_census_C4"].values()
                          for k in v["marker_classes"]})
        w("| arm | " + " | ".join(f"`{k}`" for k in klasses) + " |")
        w("|---|" + "---:|" * len(klasses))
        for arm, v in O["positive_census_C4"].items():
            w(f"| `{arm}` | " + " | ".join(str(v["marker_classes"].get(k, 0))
                                           for k in klasses) + " |")
        w("")

    # --- 5. arm S
    S = d.get("arm_S_the_supervised_classifier")
    if S:
        w("## 5. Arm S — the supervised classifier, on splits grouped by source record")
        w("")
        w(f"{S['n']} calls, {S['positives']} of them positive.")
        w("")
        w("| pass | AUROC | clean tier | bootstrap | at <1% recall | at <0.6% recall |")
        w("|---|---:|---:|---:|---:|---:|")
        for lab, v in S["passes"].items():
            ci = v["auroc_bootstrap_as_labelled"]
            w(f"| `{lab}` | {v['auroc_as_labelled']:.4f} | {v['auroc_clean_tier']:.4f} | "
              f"{ci['p2.5']:.4f}–{ci['p97.5']:.4f} | {op(v['at_1pct'])} | "
              f"{op(v['at_0.6pct'])} |")
        w("")
        w("### K4, the degeneracy census: a near-constant model reads at the ceiling")
        w("")
        w("| pass | fold | n train | n test | predicted mean | min | max | spread |")
        w("|---|---:|---:|---:|---:|---:|---:|---:|")
        for lab, v in S["passes"].items():
            for f in v["per_fold_degeneracy_census_K4"]:
                w(f"| `{lab}` | {f['fold']} | {f['n_train']} | {f['n_test']} | "
                  f"{f['predicted_mean']} | {f['predicted_min']} | {f['predicted_max']} | "
                  f"{f['spread']} |")
        w("")

    # --- 6. the price at distance
    P = d.get("the_price_at_distance")
    if P:
        w("## 6. What each operating point costs where this project operates")
        w("")
        w(P["what_it_is"])
        w("")
        w(f"For comparison, the shipped cascade: {P['the_shipped_cascade_for_comparison']}.")
        w("")
        w("| operating point | bitscore | between grid rungs | panel retention | DNA | "
          "RNA | that rung's background rate |")
        w("|---|---:|---|---:|---:|---:|---:|")
        for k, v in P["by_operating_point"].items():
            if "out_of_the_grid" in v:
                w(f"| `{k}` | {v['out_of_the_grid']} | outside "
                  f"{v['grid_spans']} | — | — | — | — |")
                continue
            w(f"| `{k}` | {v['bitscore']} | {v['between']} | "
              f"{v['panel_retention_all_percent']}% | {v['panel_retention_DNA_percent']}% | "
              f"{v['panel_retention_RNA_percent']}% | {v['background_percent']}% |")
        w("")

    # --- 7. C5
    C = d.get("C5_fixed_total_random_null", {}).get("by_arm")
    if C:
        w("## 7. C5 — the fixed-total random null")
        w("")
        w(d["C5_fixed_total_random_null"]["what_it_is"] + ".")
        w("")
        w("| rule | removed on the negative arm | on the positive arm | expected at "
          "random | draws at or below the measured cost |")
        w("|---|---:|---:|---:|---:|")
        for k, v in C.items():
            w(f"| `{k}` | {v['removed_negative']} | {v['removed_positive']} | "
              f"{v['expected_on_the_positive_arm']} | "
              f"{v['draws_at_or_below_the_measured_cost']} of {v['draws']} |")
        w("")

    w("## 8. Inputs that are committed results of merged pull requests")
    w("")
    w("| input | sha256 |")
    w("|---|---|")
    for k, v in d["inputs_that_are_committed_results"].items():
        w(f"| `{k}` ({v.get('path')}) | `{str(v.get('sha256'))[:16]}…` |")
    if P:
        w(f"| `rna_margin bitscore grid` ({P['source']['path']}) | "
          f"`{P['source']['sha256'][:16]}…` |")
    w("")
    pr = d["provenance"]
    w(f"Provenance: git `{pr['git_sha'][:12]}`, dirty `{pr['tree_dirty']}`, "
      f"script `{pr['script_sha256']}`, code `{pr['code_sha256']}`.")
    w("")
    a.out.parent.mkdir(parents=True, exist_ok=True)
    a.out.write_text("\n".join(L))
    print(f"wrote {a.out} ({len(L)} lines)")


if __name__ == "__main__":
    main()
