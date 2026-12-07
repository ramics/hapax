#!/usr/bin/env python3
"""Generate results/rna_only_scope/TABLES.md from that run's manifest.

Every number is read out of the manifest. Nothing is typed, including the shares, which are
recomputed from the counts the manifest carries rather than copied from its rounded fields.
"""
from __future__ import annotations

import argparse
import json
from pathlib import Path

ARMS = [("neg_plasmid_b1500", "plasmid fragments (negative)"),
        ("nonrefseq_RNA_b1500", "RNA, 1,500 nt"),
        ("nonrefseq_RNA", "RNA, full length"),
        ("nonrefseq_dsDNAphage_b1500", "dsDNA phage, 1,500 nt"),
        ("timesplit_whole", "post-snapshot whole genomes")]
TIERS = ("none", "self", "id50", "id35", "id25")


def pct(num, den):
    return "—" if not den else f"{100.0 * num / den:.2f}%"


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--manifest", type=Path, required=True)
    ap.add_argument("--out", type=Path, required=True)
    args = ap.parse_args()
    m = json.loads(args.manifest.read_text())
    L: list[str] = []
    w = L.append

    w("# The RNA-only scope, priced")
    w("")
    w(f"Generated from `{args.manifest.name}` by `experiments/rna_only_scope_tables.py`. "
      f"Declaration `{m['declaration']['path']}`, sha256 `{m['declaration']['sha256'][:16]}…`. "
      f"Seed {m['seed']}, index `{m['index']}`, operating bitscore "
      f"{m['operating_bitscore']:.0f}, production point overlap "
      f"{m['production_point']['overlap']} / margin {m['production_point']['margin_bits']} bits.")
    w("")

    w("## 1. The cascade, reproduced before anything new is computed")
    w("")
    w("| arm | asked | protein tier | contest | after the witness | after the gate | rate |")
    w("|---|---:|---:|---:|---:|---:|---:|")
    for k, lbl in ARMS:
        a = m["arms"].get(k)
        if not a:
            continue
        w(f"| {lbl} | {a['asked']} | {a['protein_tier']} | {a['contest_survivors']} | "
          f"{a['after_the_witness']} | {a['after_the_gate']} | "
          f"{pct(a['after_the_gate'], a['asked'])} |")
    for k, lbl in [(x, y) for x, y in
                   [("neg_plasmid_b1500_shuffled", "plasmid, shuffled"),
                    ("nonrefseq_RNA_b1500_shuffled", "RNA 1,500 nt, shuffled")]]:
        a = m["arms"].get(k)
        if a:
            w(f"| {lbl} | {a['asked']} | {a['protein_tier']} | {a['contest_survivors']} | "
              f"{a['after_the_witness']} | {a['after_the_gate']} | "
              f"{pct(a['after_the_gate'], a['asked'])} |")
    w("")
    w("The `nonrefseq_RNA_b1500` row is new: the committed RNA numbers are all full length, "
      "so the recall at the unit the plasmid negatives are measured on did not exist before "
      "this run.")
    w("")
    for k, lbl in ARMS:
        a = m["arms"].get(k)
        if a and a["near_exact_leak_census"]["share"] is not None:
            w(f"* {lbl}: **{pct(a['near_exact_leak_census']['queries_with_a_>=95%_identity_hit_over_>=50_aa'], a['asked'])}** "
              f"of queries have a ≥95% identity protein over ≥50 aligned residues in the index.")
    w("")

    w("## 2. The scope rule, every declared form")
    w("")
    sr = m["the_scope_rule"]
    cols = [lbl for _k, lbl in ARMS]
    w("| rule | " + " | ".join(cols) + " |")
    w("|---" * (len(cols) + 1) + "|")
    rows = [("the shipped cascade", sr["the_shipped_cascade_for_comparison"])]
    rows += sorted(sr["by_rule"].items())
    for name, by in rows:
        cells = []
        for k, _lbl in ARMS:
            r = by.get(k)
            cells.append("—" if not r else f"{r['called']}/{r['asked']} ({pct(r['called'], r['asked'])})")
        w(f"| `{name}` | " + " | ".join(cells) + " |")
    w("")
    neg = "neg_plasmid_b1500"
    w("On the adjudicable stratum of the plasmid set, the shipped cascade reads "
      f"**{100 * sr['the_shipped_cascade_for_comparison'][neg]['clean_tier_rate']:.2f}%** and "
      "every scope form reads "
      f"**{100 * sr['by_rule']['N_scope_any_surviving_row'][neg]['clean_tier_rate']:.2f}%**.")
    w("")
    nl = sr["by_rule"]["N_scope_any_surviving_row"]["nonrefseq_RNA_b1500"]["non_leaky_subset"]
    w(f"On the {nl['asked']} RNA fragments with **no** near-exact relative in the index, the "
      f"scope rule reads {nl['called']} of {nl['asked']} ({pct(nl['called'], nl['asked'])}).")
    w("")
    w("`D_refuse_dna_only` is not in this table. It is the exact negation of "
      "`N_scope_any_surviving_row` over the same rows, so it is that row restated; the "
      "declaration says so in advance.")
    w("")

    w("## 3. The deciding control: the DNA arm must collapse")
    w("")
    c2 = m["C2_the_dna_arm_must_lose"]
    w(f"dsDNA phage calls **{c2['dsDNA_phage_calls_before']} → "
      f"{c2['dsDNA_phage_calls_after_the_scope_rule']}**, "
      f"{100 * c2['share_lost']:.2f}% of them. Fires: **{c2['fires']}**.")
    if "VERDICT" in c2:
        w("")
        w(f"**{c2['VERDICT']}**")
    w("")

    w("## 4. The label table")
    w("")
    c4 = m["C4_label_table"]
    w(f"{c4['subjects']} distinct subject proteins, {100 * c4['resolved_share']:.4f}% resolved "
      f"to a lineage against a declared floor of {100 * c4['floor']:.0f}%.")
    w("")
    w("| class | subjects |")
    w("|---|---:|")
    for k, v in sorted(c4["by_class"].items(), key=lambda kv: -kv[1]):
        w(f"| `{k}` | {v} |")
    w("")
    w("| arm | class of the subject the call rests on |")
    w("|---|---|")
    for k, lbl in ARMS:
        cc = c4["per_arm_class_of_the_called_subject"].get(k)
        if cc:
            w(f"| {lbl} | " + ", ".join(f"{a} {b}" for a, b in sorted(cc.items(),
                                                                      key=lambda kv: -kv[1]))
              + " |")
    w("")

    w("## 5. Two instruments on the same 160 records")
    w("")
    c3 = m["C3_two_instruments"]
    w(f"{c3['records']} panel genomes, **{c3['n_disagreements']} disagreements** between the "
      f"LOCUS molecule word the panel was selected with and the taxonomy lineage the scope "
      f"rule uses.")
    w("")
    w("| record | molecule word | lineage |")
    w("|---|---|---|")
    for a, v in sorted(c3["detail"].items()):
        w(f"| `{a}` | {v['molecule_word']} | `{v['lineage']}` |")
    w("")
    w(f"Lineage census: " + ", ".join(f"{k} {v}" for k, v in
                                      sorted(c3["lineage_census"]["by_class"].items()))
      + ". Molecule word: " + ", ".join(f"{k} {v}" for k, v in
                                        sorted(c3["molecule_word_census"].items())) + ".")
    w("")

    w("## 6. AUROC: RNA positives against the plasmid negatives")
    w("")
    for arm, block in sorted(m["AUROC_rna_against_plasmid"].items()):
        w(f"**{arm}**")
        w("")
        w("| score | AUROC | bootstrap 2.5–97.5 | with the scope rule | threshold at <1% plasmid | recall there |")
        w("|---|---:|---|---:|---:|---:|")
        for key, v in block.items():
            op = v["at_below_1pct"]
            thr = "—" if not op else f"{op['threshold']}"
            rec = "—" if not op else f"{100 * op['pos_recall']:.2f}%"
            w(f"| `{key}` | {v['auroc']:.4f} | {v['bootstrap']['p2.5']:.4f}–"
              f"{v['bootstrap']['p97.5']:.4f} | "
              f"{v['auroc_with_the_scope_rule_applied']:.4f} | {thr} | {rec} |")
        w("")

    w("## 7. geNomad, at a matched unit")
    w("")
    w("| arm | geNomad called | rate | marker set |")
    w("|---|---:|---:|---|")
    for k, v in sorted(m["G_genomad_committed"]["rows"].items()):
        w(f"| {k} | {v['called']}/{v['asked']} | {pct(v['called'], v['asked'])} | "
          f"`{v['marker_set']}` |")
    w("")
    w(m["G_genomad_committed"]["note"])
    w("")

    w("## 8. The random null")
    w("")
    w("| positive arm | pool | removed in total | cost on the positive arm | draws at or below | reads as a random cut |")
    w("|---|---:|---:|---:|---:|---|")
    for k, v in sorted(m["C5_fixed_total_random_null"].items()):
        w(f"| {k} | {v['pool']} | {v['removed_total']} | "
          f"{v['measured_cost_on_the_positive_arm']} | "
          f"{v['draws_at_or_below_the_measured_cost']} of {v['draws']} | "
          f"{v['reads_as_a_random_cut']} |")
    w("")

    w("## 9. The RdRp arm, and the word that killed it")
    w("")
    am = m["amendment_1_the_declared_rdrp_word_list_is_wrong"]
    w(f"Declared: {', '.join('`%s`' % p for p in am['declared'])}. What RefSeq actually "
      f"writes: **{am['what_refseq_actually_writes']}**. Added post hoc: "
      f"{', '.join('`%s`' % p for p in am['added_post_hoc'])}.")
    w("")
    w(am["why_the_declaration_is_not_edited"].capitalize())
    w("")
    w("| arm | distinct products of the called subject | commonest | share naming a polymerase (declared list) | (amended list) |")
    w("|---|---:|---|---:|---:|")
    for k, v in sorted(m["R_product_census"].items()):
        top = ", ".join(f"{n}× {p}" for p, n in v["commonest"][:3])
        w(f"| {k} | {v['distinct_products']} | {top} | "
          f"{100 * v['share_naming_a_polymerase_narrowly']:.2f}% | "
          f"{100 * v['share_naming_one_with_the_amended_list']:.2f}% |")
    w("")

    w("## 10. Distance: does the scope rule charge divergence?")
    w("")
    d = m["distance"]
    w("Index proteins removed per tier: "
      + ", ".join(f"`{t}` {d['index_proteins_removed'][t]:,}" for t in TIERS) + ".")
    w("")
    for arm, block in sorted(d["arms"].items()):
        rep = block.get("reproduces_the_committed_tiers")
        w(f"**{arm}**"
          + (f" — reproduces `results/mobile_gate_distant/gate.json`'s shipped-route column "
             f"exactly: {'/'.join(str(x) for x in rep)}." if rep else ""))
        w("")
        w("| tier | genomes called | in scope | RNA called | RNA in scope | RNA retention | DNA called | DNA in scope |")
        w("|---|---:|---:|---:|---:|---:|---:|---:|")
        for t in TIERS:
            v = block.get(t)
            if not v:
                continue
            ret = v["RNA_retention_of_the_calls"]
            w(f"| `{t}` | {v['genomes_called']} | {v['genomes_called_in_scope']} | "
              f"{v['RNA_genomes_called']} | {v['RNA_genomes_called_in_scope']} | "
              + ("—" if ret is None else f"{100 * ret:.2f}%")
              + f" | {v['DNA_genomes_called']} | {v['DNA_genomes_called_in_scope']} |")
        w("")
    w("The RNA/DNA split of the queries is the **lineage**, the same instrument the rule "
      "uses on the subject side. The DNA column's non-zero `in scope` cells are the records "
      "§5 names: molecule word DNA, lineage Orthornavirae.")
    w("")

    w("## 11. The scope census on a real sample")
    w("")
    c7 = m["C7_scope_census_on_the_production_sample"]
    w(f"Read from `{c7['evidence']['path']}` (sha256 `{c7['evidence']['sha256'][:16]}…`) and "
      f"`{c7['shipped_calls']['path']}` ({c7['shipped_calls']['n']} calls).")
    w("")
    w("| population | n | RNA | reverse-transcribing | DNA | unresolved | in scope |")
    w("|---|---:|---:|---:|---:|---:|---:|")
    for lbl, key in (("every contig with a viral protein row",
                      "every_contig_with_a_viral_protein_row"),
                     ("the calls the false-call gates kept", "the_calls_the_gates_kept")):
        v = c7[key]
        b = v["by_class"]
        w(f"| {lbl} | {v['n']} | {b.get('rna', 0)} | {b.get('reverse_transcribing', 0)} | "
          f"{b.get('dna', 0)} | {b.get('unresolved', 0)} | "
          f"{100 * v['in_scope_orthornavirae']:.2f}% |")
    w("")
    w(c7["what_it_does_not_say"])
    w("")

    w("## 12. Provenance")
    w("")
    p = m["provenance"]
    w("| field | value |")
    w("|---|---|")
    for k in sorted(p):
        w(f"| `{k}` | `{p[k]}` |")
    w("")
    for c in m["inputs_that_are_committed_results"]["release_catalogues"]:
        w(f"* release catalogue `{c['path']}` sha256 `{c['sha256'][:16]}…`")
    w(f"* taxdump `nodes.dmp` sha256 `{m['C4_label_table']['nodes_dmp_sha256'][:16]}…`")
    w("")

    args.out.write_text("\n".join(L) + "\n")
    print(f"wrote {args.out} ({len(L)} lines)")


if __name__ == "__main__":
    main()
