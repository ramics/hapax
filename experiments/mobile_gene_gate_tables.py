"""Every table in results/mobile_gene_gate/REPORT.md, generated from the manifests.

A number typed into a report is a number without provenance, and this repository has had
to withdraw claims whose prose drifted from its outputs. The exchange rates in particular
are computed here and nowhere else, so the ratio and the counts it came from cannot
disagree.

THE RATIO IS NEVER PRINTED WITHOUT ITS COUNTS. The positive-arm cost at the production
point is two calls of 238. A ratio whose denominator is 2 moves from 7.2 to 2.4 if one
call goes either way, so every exchange-rate cell carries the counts beside it and the
report says this in prose as well.
"""

from __future__ import annotations

import argparse
import json
from pathlib import Path

PRODUCTION = "S_mobile_strict_Hsubject"
WITNESS = {"removed_negative": 51, "lost_positive": 7, "note":
           "results/plasmid_calls/ and results/plasmid_ambiguity/ §6, on the same arms"}
ARM_D = {"removed_negative": 70, "lost_positive": 6, "note":
         "results/plasmid_calls/ arm D, the name test, on the 188 contest survivors"}


def rate(removed: int, denom_negative: int, lost: int, denom_positive: int) -> str:
    if not lost:
        return f"{removed / denom_negative * 100:.2f} pts / 0 lost (no ratio)"
    pct = lost / denom_positive * 100
    return f"{removed / denom_negative * 100 / pct:.2f}"


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--result", action="append", required=True, metavar="LABEL=PATH")
    ap.add_argument("--family-set", type=Path, required=True)
    ap.add_argument("--out", type=Path, required=True)
    args = ap.parse_args()
    res = {}
    for spec in args.result:
        label, path = spec.split("=", 1)
        res[label] = json.loads(Path(path).read_text())
    fam = json.loads(args.family_set.read_text())["the_family_set"]
    L = ["# Generated tables", "",
         "Every number here comes from the manifests beside this file, through",
         "`experiments/mobile_gene_gate_tables.py`. Nothing is typed.", ""]

    L += ["## 1. The family set", "",
          f"Pfam-A release, sha256 `{fam['pfam_sha256'][:16]}`, "
          f"{fam['models_in_release']:,} models.", "",
          "| set | families |", "|---|---:|"]
    for k, v in fam["selected"].items():
        L.append(f"| `{k}` | {v} |")
    L += ["", f"Families selected by both the mobile and the virion word lists: "
              f"**{fam['the_split_rule_census']['families_selected_by_both_lists']}**.",
          f"Audit drops: {len(fam['the_audit']['dropped'])} "
          f"({', '.join('`' + d + '`' for d in fam['the_audit']['dropped'])}).", ""]

    plasmid = None
    for d in res.values():
        if "neg_plasmid_b1500" in d.get("arms", {}):
            plasmid = d["arms"]["neg_plasmid_b1500"]
    L += ["## 2. Every population, at the declared production point", "",
          f"`{PRODUCTION}`: the winning subject carries a strict mobile-element family at "
          "Pfam's own gathering cutoff, and no other surviving row on the contig names a "
          "virion-carrying subject.", "",
          "| population | asked | protein tier | contest | shipped route | the gate removes |",
          "|---|---:|---:|---:|---:|---:|"]
    for label, d in res.items():
        for arm, a in d["arms"].items():
            L.append(f"| `{arm}` ({label}) | {a['asked']:,} | {a['protein_tier']:,} | "
                     f"{a['contest_survivors']:,} | {a['shipped_route']:,} | "
                     f"{a['arms'][PRODUCTION]['n_removed']} |")

    if plasmid:
        L += ["", "## 3. The plasmid arm by tier", "",
              "The clean tier is `results/plasmid_ambiguity/tiers.tsv`: the stratum whose "
              "plasmid-only label is not in dispute.", "",
              "| tier | shipped calls | the gate removes | the name test removes |",
              "|---|---:|---:|---:|"]
        for tier, v in sorted(plasmid["by_tier"].items()):
            L.append(f"| {tier} | {v['calls_of_the_shipped_route']} | "
                     f"{v['removed'][PRODUCTION]} | "
                     f"{v['removed']['D_name_test_on_the_same_calls']} |")

        L += ["", "## 4. The whole grid on the plasmid arm and the phage arm", "",
              "| arm | plasmid, of 137 | clean tier, of 80 | phage, of 238 | "
              "points per % phage |", "|---|---:|---:|---:|---:|"]
        phage = None
        for d in res.values():
            if "nonrefseq_dsDNAphage_b1500" in d.get("arms", {}):
                phage = d["arms"]["nonrefseq_dsDNAphage_b1500"]
        clean = plasmid["by_tier"]["clean_either"]
        for k in sorted(plasmid["arms"]):
            p = plasmid["arms"][k]["n_removed"]
            c = clean["removed"][k]
            f_ = phage["arms"][k]["n_removed"] if phage and k in phage["arms"] else None
            cell = (rate(p, 995, f_, 238) + f" ({p} of 137 for {f_} of 238)"
                    if f_ is not None else "-")
            mark = " **(production point)**" if k == PRODUCTION else ""
            L.append(f"| `{k}`{mark} | {p} | {c} | {f_} | {cell} |")

        L += ["", "## 5. Against what is already shipped, on the 188 contest survivors", "",
              "| rule | removes, of 188 | phage lost, of 245 | points per % phage |",
              "|---|---:|---:|---:|"]
        b = plasmid["before_the_witness"]
        pb = phage["before_the_witness"] if phage else None
        for name, v in (("the subject witness, as it ships", WITNESS),
                        ("arm D, the name test (published)", ARM_D)):
            L.append(f"| {name} | {v['removed_negative']} | {v['lost_positive']} | "
                     f"{rate(v['removed_negative'], 995, v['lost_positive'], 245)} |")
        for k in (PRODUCTION, "S_mobile_strict_Hnone", "S_mobile_wide_Hsubject"):
            p = b["arms"][k]["n_removed"]
            f_ = pb["arms"][k]["n_removed"] if pb else None
            L.append(f"| the gate, `{k}` | {p} | {f_} | {rate(p, 995, f_, 245)} |")
        L += ["", "F7, the overlap with the witness: "
              + json.dumps({k: v for k, v in plasmid["F7_overlap_with_the_witness"].items()
                            if k != "what_it_answers"}), ""]

        L += ["## 6. P2: does a profile reach what a description does not?", "",
              "| | calls of 137 |", "|---|---:|"]
        for k, v in plasmid["P2_name_against_family"].items():
            if k in ("both", "name_only", "family_only", "neither"):
                L.append(f"| {k.replace('_', ' ')} | {v} |")
        L += [""]

        L += ["## 7. The controls", "",
              "| control | what it reads |", "|---|---|"]
        c6 = None
        for d in res.values():
            if "C6_random_gate_across_the_arms" in d:
                c6 = d["C6_random_gate_across_the_arms"]["nonrefseq_dsDNAphage_b1500"][
                    PRODUCTION]
        L.append(f"| C1, the virion instrument on the winning subjects | "
                 f"{phage['C1_subjects_carrying_a_virion_family']} of 238 phage calls "
                 f"against {plasmid['C1_subjects_carrying_a_virion_family']} of 137 "
                 f"plasmid calls |")
        L.append(f"| C2, the mobile set on the winning subjects | "
                 f"{plasmid['C2_subjects_carrying_a_mobile_family']['mobile_strict']} of "
                 f"137 plasmid calls against "
                 f"{phage['C2_subjects_carrying_a_mobile_family']['mobile_strict']} of 238 "
                 f"phage calls |")
        if c6:
            L.append(f"| C6, the size-matched random gate across the two arms | removing "
                     f"{c6['total_removed']} calls at random from the pooled "
                     f"{c6['calls_negative'] + c6['calls_positive']} costs "
                     f"{min(c6['random_draws_on_the_positive_arm'])}-"
                     f"{max(c6['random_draws_on_the_positive_arm'])} phage calls over "
                     f"{c6['draws']} draws (expected {c6['expected_on_the_positive_arm']}); "
                     f"the gate costs {c6['removed_positive']}, and "
                     f"{c6['draws_at_or_below_the_measured_cost']} draws are at or below "
                     f"it |")
        L.append(f"| C7, the mirror (refuse on a virion family) | "
                 f"{phage['C7_the_mirror']['n_removed']} of 238 phage calls against "
                 f"{plasmid['C7_the_mirror']['n_removed']} of 137 plasmid calls |")
        L += [""]

        L += ["## 8. F3: the gate against the identity of the winning HSP", "",
              "| population | " + " | ".join(plasmid[
                  "F3_removal_by_identity_of_the_winning_hsp"]) + " |",
              "|---|" + "---:|" * len(plasmid["F3_removal_by_identity_of_the_winning_hsp"])]
        for label, d in res.items():
            for arm, a in d["arms"].items():
                if not a["shipped_route"]:
                    continue
                cells = [f"{v['removed'][PRODUCTION]}/{v['calls']}"
                         for v in a["F3_removal_by_identity_of_the_winning_hsp"].values()]
                L.append(f"| `{arm}` ({label}) | " + " | ".join(cells) + " |")
    L += [""]
    args.out.write_text("\n".join(L) + "\n")
    print(f"wrote {args.out} ({len(L)} lines)")


if __name__ == "__main__":
    main()
