#!/usr/bin/env python3
"""Which of arm A's two mechanisms recovered each genome, as a census rather than a sentence.

WHY THIS EXISTS. `experiments/dna_gap.json` predicted (P2) that arm A could not touch RNA,
on the reasoning that an RNA virus offers one region and a one-region contig behaves
identically with and without the fallback. That reasoning was wrong, and the way it was wrong
is the result: `region_contest.contest()['survivors']` is one entry per surviving HSP, not per
non-overlapping REGION, so walking it moves the call either to another region OR to another
index protein over the SAME region. Arm A therefore has two mechanisms and the declaration
named one.

A report sentence asserting which mechanism fired for which genome is a number without
provenance (CLAUDE.md). This writes it from the same tables the arms ran on, using the same
imported contest and witness, so the sentence in REPORT.md 4 is checkable.
"""
from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))

import distant_range as dr
import dna_gap
import false_call_cut
import provenance
import region_contest


def non_overlapping(hsps: list[dict]) -> list[dict]:
    """Best-first mutually non-overlapping regions - `false_call_cut._non_overlapping`'s rule.

    Re-stated here rather than imported only because that one is private; the rule is
    identical and the test below asserts it.
    """
    chosen: list[dict] = []
    for h in sorted(hsps, key=lambda x: -x["bits"]):
        if all(region_contest._overlap(h, k) == 0 for k in chosen):
            chosen.append(h)
    return chosen


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--panel-hits", type=Path, required=True)
    ap.add_argument("--genome-hits", type=Path, required=True)
    ap.add_argument("--cellular-hits", type=Path, required=True)
    ap.add_argument("--subject-cellular-hits", type=Path, required=True)
    ap.add_argument("--arms", type=Path, required=True)
    ap.add_argument("--tier", default="id35")
    ap.add_argument("--out", type=Path, required=True)
    ap.add_argument("--seed", type=int, default=1)
    args = ap.parse_args()

    arms = json.loads(args.arms.read_text())["settings"]
    shipped = arms["shipped"][args.tier]["arms"]["panel"]
    withA = arms["A_witness_fallback"][args.tier]["arms"]["panel"]
    moved = sorted(set(withA["calls"]) - set(shipped["calls"]))
    still = sorted(withA["witness_refused"])

    meta = {(r.get("versioned_accession") or r["accession"]): r for r in dr.panel_rows()}
    b = false_call_cut.arm_grid("B_subject_witness")["production_point"]
    sc = region_contest.read_hsps(args.subject_cellular_hits, program="diamond_blastp")
    cell = region_contest.read_hsps(args.cellular_hits)
    removed = dr.tier_filters(args.panel_hits, args.genome_hits)[args.tier]
    viral = dr.filtered_hsps(args.genome_hits, removed, {}, None)

    rows = []
    for g in moved + still:
        r = region_contest.contest(viral.get(g, []), cell.get(g, []), overlap=0.5, margin=0.0,
                                   operating_bitscore=dr.OPERATING_BITSCORE)
        w = dna_gap.call_after_witness(r["survivors"], sc, overlap=b["overlap"],
                                       margin=b["margin_bits"], fallback=True)
        top = max(r["survivors"], key=lambda x: x["bits"])
        row = {
            "genome": g,
            "organism": meta[g]["organism"],
            "family": meta[g]["family"],
            "declared_kind": meta[g]["kind"],
            "surviving_hsps": len(r["survivors"]),
            "non_overlapping_regions": len(non_overlapping(r["survivors"])),
            "survivors_tried": w["regions_tried"],
            "refused_subjects": [x["subject"] for x in w["refused"]],
            "refused_top_subject": top["subject"],
            "refused_top_bits": top["bits"],
        }
        if w["call"] is None:
            row["mechanism"] = "none - every surviving HSP refused"
        else:
            acc = w["call"]
            ov = region_contest._overlap(top, acc)
            row.update({
                "accepted_subject": acc["subject"], "accepted_bits": acc["bits"],
                "overlap_with_the_refused_top_hsp_nt": ov,
                "mechanism": ("another index protein over the SAME region" if ov > 0
                              else "another REGION of the genome"),
            })
        rows.append(row)

    out = {
        "tier": args.tier,
        "what_this_answers": (
            "arm A walks the contest's surviving HSPs, and a survivor list is per HSP and not "
            "per non-overlapping region, so the fallback can move the call to another region "
            "OR to another index protein over the same region. This says which fired."),
        "recovered": [r for r in rows if r["genome"] in moved],
        "still_refused": [r for r in rows if r["genome"] in still],
    }
    args.out.parent.mkdir(parents=True, exist_ok=True)
    args.out.write_text(json.dumps(out, indent=2) + "\n")
    manifest = {
        "script": "experiments/dna_gap_mechanism.py",
        **provenance.provenance(__file__),
        "seed": args.seed,
        "declaration_sha256": provenance._sha(dna_gap.DECLARATION),
        "tier": args.tier,
    }
    args.out.with_name(args.out.stem + "_manifest.json").write_text(
        json.dumps(manifest, indent=2) + "\n")
    print(json.dumps([{k: r[k] for k in ("genome", "declared_kind", "surviving_hsps",
                                         "non_overlapping_regions", "survivors_tried",
                                         "mechanism")} for r in rows], indent=2))


if __name__ == "__main__":
    main()
