#!/usr/bin/env python3
"""The DNA cell of the distant range: why it is missed, and two rules that might close it.

READ `experiments/dna_gap.json` FIRST. It is the pre-declaration - the question, the defect
each arm names, five predictions and the kill conditions - written and committed before any
arm here ran, and its sha256 is in every manifest this script writes.

WHAT THIS IS NOT. It is not a new instrument. The panel, the identity tiers, the distance
axis, the negatives and the competitors' columns are all `results/distant_range/`'s, and
every one of them is imported from `distant_range.py` rather than rebuilt. A second copy of
a removal rule is how two scripts come to disagree about what the denominator was. What is
new is only the two rules below and the stage curve beside them.

WHY THE ARMS ARE ABOUT THE GATES AND NOT THE SEARCH. The decomposition was read off the
committed outputs before the declaration was written, and it is in the declaration: of the
7 DNA genomes the shipped cascade misses at 20-30% realised identity, the bare protein tier
finds 5 of them. They are lost by hapax's own false-call gates - the region contest and the
subject witness - both of which ask whether a cellular protein explains the sequence better.
A phage or a giant virus shares genes with cellular life and an RNA virus is one polyprotein,
so the whole cost of hapax's specificity rule is charged to DNA. CLAUDE.md and that run's own
manifest both already said in writing that this would happen ("stated, not separated"); this
script separates it.
"""
from __future__ import annotations

import argparse
import collections
import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))

import distant_range as dr
import false_call_cut
import provenance
import region_contest

DECLARATION = Path(__file__).resolve().parent / "dna_gap.json"


# ------------------------------------------------------------------ arm A: witness fallback
def call_after_witness(survivors: list[dict], subject_cellular: dict, *,
                       overlap: float, margin: float, fallback: bool) -> dict:
    """The contig's call once the witness has had its say, with or without the fallback.

    `fallback=False` is what main ships: the witness is asked about the contest's ARGMAX
    alone, and a refusal drops the contig. `fallback=True` is arm A: the witness is asked
    about each surviving region in decreasing bitscore and the call is the first it does not
    refuse, so a refusal drops a REGION. The contig is refused only when every survivor is.

    WHY THIS IS NOT THE AGREEMENT RULE SPEC 11.23 KILLED, or the corroboration rule 11.26
    killed. Both of those ADD a requirement - two distinct subjects, 5% union coverage, a
    second viral gene - and both cost sensitivity by construction. This adds none: a contig
    whose survivor list holds one region behaves identically under both settings, which is
    why it cannot cost an RNA genome built of one polyprotein. It is the same witness applied
    to the set the contest already computed and already returns.

    The witness itself is `false_call_cut.witness_refuses`, imported. The only thing this
    function decides is how many times to ask it.
    """
    ranked = sorted(survivors, key=lambda x: -x["bits"])
    refusals = []
    for cand in ranked if fallback else ranked[:1]:
        w = false_call_cut.witness_refuses(cand, subject_cellular, overlap=overlap,
                                           margin=margin)
        if not w:
            return {"call": cand, "refused": refusals,
                    "regions_tried": len(refusals) + 1}
        refusals.append(w)
    return {"call": None, "refused": refusals, "regions_tried": len(refusals)}


# ------------------------------------------------- arm B: region-restricted bitscore contest
def contest_region_restricted(viral: list[dict], cellular: list[dict], *, overlap: float,
                              margin: float, operating_bitscore: float,
                              scale: bool) -> dict:
    """The region contest with each side's bits scaled to the contested region.

    THE DEFECT THIS NAMES. `region_contest.contest` admits as a rival every cellular HSP
    covering at least `overlap` of the VIRAL HSP's span, then compares raw bitscores. A
    cellular alignment ten times longer than the viral one carries into that comparison all
    the bits it earned OUTSIDE the contested region, and wins a region it merely spans. The
    rule is not mis-thresholded; the quantity is wrong.

    THE CHANGE. Each side's bits are multiplied by the fraction of its OWN span that lies
    inside the overlap, for the viral HSP and every rival alike. Scaling one side only would
    be a thumb on the scale in a known direction, which is the shape of defect
    `results/distant_range/` found three of.

    `scale=False` MUST reproduce `region_contest.contest` exactly, and
    `verify_scale_off_equals_shipped` asserts it does on every arm before any arm B number is
    read. That is the control that makes this a change of quantity rather than a rewrite: if
    the unscaled path disagrees with the shipped rule, the scaled path's numbers say nothing
    about scaling.
    """
    survivors = []
    strata: collections.Counter = collections.Counter()
    for v in viral:
        if v["bits"] < operating_bitscore:
            continue
        span = v["qe"] - v["qs"] + 1
        if span <= 0:
            raise ValueError(
                f"HSP {v.get('subject')!r} has qs={v['qs']} > qe={v['qe']}; normalise "
                f"minus-strand coordinates before the contest (read_hsps does)")
        rivals = [c for c in cellular if region_contest._overlap(v, c) >= overlap * span]
        if not rivals:
            strata["no_cellular_hit_over_the_region"] += 1
            survivors.append(v)
            continue

        def restricted(h: dict) -> float:
            if not scale:
                return h["bits"]
            own = h["qe"] - h["qs"] + 1
            if own <= 0:
                raise ValueError(f"rival {h.get('subject')!r} has a non-positive span")
            return h["bits"] * region_contest._overlap(v, h) / own

        v_bits = restricted(v)
        best = max(rivals, key=restricted)
        if v_bits > restricted(best) + margin:
            strata["viral_hit_wins_its_region"] += 1
            survivors.append(dict(v, rival_bits=best["bits"], rival=best["subject"]))
        else:
            strata["cellular_hit_explains_the_region_better"] += 1
    call = max(survivors, key=lambda x: x["bits"]) if survivors else None
    return {"call": call, "strata": strata, "survivors": survivors}


def verify_scale_off_equals_shipped(viral: dict, cellular: dict, names, *, overlap, margin,
                                    operating_bitscore) -> dict:
    """Assert the unscaled path IS the shipped rule, contig by contig, before arm B is read.

    A control that cannot fail is worthless, so this compares the survivor SETS and the
    chosen call, not just the count of calls: two rules can call the same contigs through
    different regions, and arm A then behaves differently under them.
    """
    disagreements = []
    for name in names:
        v, c = viral.get(name, []), cellular.get(name, [])
        a = region_contest.contest(v, c, overlap=overlap, margin=margin,
                                   operating_bitscore=operating_bitscore)
        b = contest_region_restricted(v, c, overlap=overlap, margin=margin,
                                      operating_bitscore=operating_bitscore, scale=False)
        key = lambda r: (sorted((h["subject"], h["qs"], h["qe"]) for h in r["survivors"]),
                         None if r["call"] is None else
                         (r["call"]["subject"], r["call"]["qs"], r["call"]["qe"]))
        if key(a) != key(b):
            disagreements.append(name)
    return {"compared": len(list(names)), "disagreements": disagreements,
            "agrees": not disagreements}


# ------------------------------------------------------------------------------ the arm pass
def stage_curve(names, viral: dict, cellular: dict, subject_cellular: dict | None, *,
                overlap, margin, b_overlap, b_margin, operating_bitscore,
                scale: bool, fallback: bool) -> dict:
    """Tier -> contest -> witness over one arm, recording the call set at each stage.

    Every stage's call set is kept, not just the last, because the question the declaration's
    arm C asks is the exchange rate between them and a single end-to-end number cannot answer
    it.
    """
    tier_called, contest_called, witness_called = [], [], []
    witness_refusals: dict[str, list] = {}
    strata: collections.Counter = collections.Counter()
    for name in names:
        v = viral.get(name, [])
        if not v or max(h["bits"] for h in v) < operating_bitscore:
            continue
        tier_called.append(name)
        r = contest_region_restricted(v, cellular.get(name, []), overlap=overlap,
                                      margin=margin,
                                      operating_bitscore=operating_bitscore, scale=scale)
        strata.update(r["strata"])
        if r["call"] is None:
            continue
        contest_called.append(name)
        if subject_cellular is None:
            continue
        w = call_after_witness(r["survivors"], subject_cellular, overlap=b_overlap,
                               margin=b_margin, fallback=fallback)
        if w["call"] is not None:
            witness_called.append(name)
        else:
            witness_refusals[name] = [x["subject"] for x in w["refused"]]
    asked = len(list(names))
    def rate(n): return round(100.0 * n / asked, 4) if asked else None
    return {
        "asked": asked,
        "tier": {"called": len(tier_called), "rate_over_asked_percent": rate(len(tier_called))},
        "after_region_contest": {"called": len(contest_called),
                                 "rate_over_asked_percent": rate(len(contest_called)),
                                 "strata": dict(strata)},
        "after_subject_witness": {
            "called": len(witness_called) if subject_cellular is not None else None,
            "rate_over_asked_percent": rate(len(witness_called))
            if subject_cellular is not None else None,
            "refused": len(witness_refusals),
            "applied": subject_cellular is not None},
        "calls": sorted(witness_called if subject_cellular is not None else contest_called),
        "tier_calls": sorted(tier_called),
        "contest_calls": sorted(contest_called),
        "witness_refused": {k: v for k, v in sorted(witness_refusals.items())},
    }


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--panel-hits", type=Path, required=True)
    ap.add_argument("--genome-hits", type=Path, required=True)
    ap.add_argument("--viral-hits", action="append", required=True, metavar="ARM=PATH")
    ap.add_argument("--cellular-hits", action="append", required=True, metavar="ARM=PATH")
    ap.add_argument("--subject-cellular-hits", type=Path, required=True,
                    help="blastp of the implicated viral subjects vs sprot_nonviral. "
                         "REQUIRED here: without it the witness is not applied and every "
                         "arm below would be the contest's rate under the cascade's label")
    ap.add_argument("--background-members", type=Path, required=True)
    ap.add_argument("--background-long-members", type=Path, required=True)
    ap.add_argument("--protein-family", type=Path)
    ap.add_argument("--axis", type=Path, required=True)
    ap.add_argument("--tiers", default="self,id50,id35,id25")
    ap.add_argument("--null-seeds", type=int, default=5)
    ap.add_argument("--out", type=Path, required=True)
    ap.add_argument("--seed", type=int, default=1)
    args = ap.parse_args()

    rows = dr.panel_rows()
    meta = {(r.get("versioned_accession") or r["accession"]): r for r in rows}
    protein_family = (json.loads(args.protein_family.read_text())
                      if args.protein_family else {})
    axis_all = json.loads((args.axis / "axis.json").read_text())
    filters = dr.tier_filters(args.panel_hits, args.genome_hits)
    overlap, margin = region_contest.production_point()
    b_point = false_call_cut.arm_grid("B_subject_witness")["production_point"]
    b_overlap, b_margin = b_point["overlap"], b_point["margin_bits"]

    cellular = {arm: region_contest.read_hsps(Path(path)) for arm, path in
                (spec.split("=", 1) for spec in args.cellular_hits)}
    subject_cellular = region_contest.read_hsps(args.subject_cellular_hits,
                                                program="diamond_blastp")
    viral_paths = dict(spec.split("=", 1) for spec in args.viral_hits)

    members = {"panel": sorted(meta),
               "background_taxonomic": [l.strip() for l in args.background_members.open()
                                        if l.strip()],
               "background_long": [l.strip() for l in args.background_long_members.open()
                                   if l.strip()]}
    for seed in range(1, args.null_seeds + 1):
        members[f"shuffled_s{seed}"] = [f"{g}_shuf_s{seed}" for g in sorted(meta)]

    # The four settings the declaration names. `shipped` must reproduce
    # results/distant_range/cascade.json; it is the control the other three are read against.
    settings = {"shipped": (False, False), "A_witness_fallback": (False, True),
                "B_region_restricted": (True, False), "A_and_B": (True, True)}

    result: dict = {"verify": {}, "settings": {}}
    tiers = [t.strip() for t in args.tiers.split(",") if t.strip()]
    for tier in tiers:
        removed = filters[tier]
        per_tier_viral = {}
        for arm, names in members.items():
            per_tier_viral[arm] = dr.filtered_hsps(Path(viral_paths[arm]), removed,
                                                   protein_family, None)
        result["verify"][tier] = {
            arm: verify_scale_off_equals_shipped(
                per_tier_viral[arm], cellular.get(arm, {}), members[arm], overlap=overlap,
                margin=margin, operating_bitscore=dr.OPERATING_BITSCORE)
            for arm in ("panel", "background_taxonomic")}
        for name, (scale, fallback) in settings.items():
            per_arm = {}
            for arm, names in members.items():
                per_arm[arm] = stage_curve(
                    names, per_tier_viral[arm], cellular.get(arm, {}), subject_cellular,
                    overlap=overlap, margin=margin, b_overlap=b_overlap, b_margin=b_margin,
                    operating_bitscore=dr.OPERATING_BITSCORE, scale=scale, fallback=fallback)
            calls = {n: 1.0 for n in per_arm["panel"]["calls"]}
            axis = axis_all[tier]
            result["settings"].setdefault(name, {})[tier] = {
                "index_proteins_removed": len(removed),
                "arms": per_arm,
                "all": dr.retention_by_bin(calls, axis, meta),
                "DNA": dr.retention_by_bin(calls, axis, meta, kind="DNA"),
                "RNA": dr.retention_by_bin(calls, axis, meta, kind="RNA"),
                "DNA_at_most_10kb": dr.retention_by_bin(calls, axis, meta, kind="DNA",
                                                        max_length=10_000),
                "RNA_at_most_10kb": dr.retention_by_bin(calls, axis, meta, kind="RNA",
                                                        max_length=10_000),
            }

    bad = {t: v for t, v in result["verify"].items()
           if not all(a["agrees"] for a in v.values())}
    if bad:
        raise SystemExit(
            f"the unscaled path disagrees with region_contest.contest on {sorted(bad)}; no "
            f"arm B number is reportable until that is chased, because the scaling is then "
            f"not the only difference between the two paths")

    args.out.mkdir(parents=True, exist_ok=True)
    (args.out / "arms.json").write_text(json.dumps(result, indent=2) + "\n")
    manifest = {
        "script": "experiments/dna_gap.py",
        **provenance.provenance(__file__),
        "seed": args.seed,
        "declaration_sha256": provenance._sha(DECLARATION),
        "distant_range_declaration_sha256": provenance._sha(dr.DECLARATION),
        "panel_sha256": provenance._sha(dr.PANEL),
        "region_contest_rule_sha256": provenance._sha(region_contest.RULE),
        "false_call_cut_rule_sha256": provenance._sha(false_call_cut.RULE),
        "operating_point": {"contest_overlap": overlap, "contest_margin": margin,
                            "witness_overlap": b_overlap, "witness_margin": b_margin,
                            "operating_bitscore": dr.OPERATING_BITSCORE},
        "tiers": tiers,
        "settings": {k: {"region_restricted_bitscore": s, "witness_fallback": f}
                     for k, (s, f) in settings.items()},
        "cellular_index": "sprot_nonviral",
        "the_control": ("`shipped` is the same code path as "
                        "results/distant_range/cascade.json and must reproduce it; "
                        "verify_scale_off_equals_shipped additionally asserts the unscaled "
                        "contest IS region_contest.contest, survivor set and chosen call, "
                        "contig by contig"),
    }
    (args.out / "arms_manifest.json").write_text(json.dumps(manifest, indent=2) + "\n")

    brief = {}
    for name in settings:
        t = result["settings"][name].get("id35", {})
        if not t:
            continue
        brief[name] = {
            "DNA_20_30": t["DNA"].get("[20,30)", {}).get("retention_percent"),
            "DNA_30_35": t["DNA"].get("[30,35)", {}).get("retention_percent"),
            "RNA_20_30": t["RNA"].get("[20,30)", {}).get("retention_percent"),
            "RNA_30_35": t["RNA"].get("[30,35)", {}).get("retention_percent"),
            "background_percent":
                t["arms"]["background_taxonomic"]["after_subject_witness"]
                ["rate_over_asked_percent"],
            "null_s1_calls": len(t["arms"]["shuffled_s1"]["calls"]),
        }
    print(json.dumps(brief, indent=2))


if __name__ == "__main__":
    main()
