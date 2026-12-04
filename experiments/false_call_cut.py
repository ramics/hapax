#!/usr/bin/env python3
"""Four declared arms for cutting the viral route's residual false calls, and their costs.

WHY THIS EXPERIMENT EXISTS. `results/region_contest/` took the protein tier's false-call
rate on real Kraken2-named background from 17.53% to 1.56% measured / 1.80% as the cascade
ships it, at zero measured sensitivity cost at every ladder rung in both nucleic-acid types.
geNomad 1.9 reads 0.16% on the same arm while scoring every contig down to 200 nt, so the
remaining gap is about ten-fold and Imo asked on 2026-12-04 whether it closes without losing
sensitivity.

WHAT IS LEFT TO CUT, AND WHY SOME OF IT SHOULD NOT BE. 110 survivors of 7,046. Their median
contig is 634 nt and 84 of the 110 are under 1,500 nt. Length-controlled, 57.7% of the 26
above 1,500 nt carry cellular protein OUTSIDE the called region - a host contig with a viral
island - against 14.3% below it. A bacterial contig carrying a prophage genuinely contains
viral protein, so an arm that cuts the rate by removing that class is removing calls that are
probably correct, and two of the four arms here are declared in advance as expected to do
exactly that.

THE ARMS, THEIR GRIDS, THEIR PRODUCTION POINTS, THE WAYS THEY COULD BE WRONG, THE DECISION
RULE AND A WRITTEN PREDICTION PER ARM ARE PRE-DECLARED in `experiments/false_call_cut.json`,
committed before any of them had been run - before the wide comparator existed as an index at
all. This module reads that file and raises rather than carrying a default, same as
`region_contest.py` and `library_facts.py`: a rule whose operating point is chosen after the
result is not a rule.

  A  wider comparator   the region contest, unchanged, against uniref50_nonviral instead of
                        sprot_nonviral. NO NEW CODE AT ALL - it is `region_contest.py` with a
                        different `--cellular-hits`, which is the point: the lever is which
                        index you consult, not what you do with it.
  B  subject witness    the contest's question one level up: does a cellular protein explain
                        the region OF THE REFERENCE that this contig matched better? On a
                        634 nt median contig that is where the length to answer it lives.
  C  corroboration      require a second surviving viral region on contigs with room for two
                        genes. The ladder CANNOT validate this arm; see below.
  D  dominance          require the viral-best share of the contig's protein-explained span
                        to reach f. Expected to remove the prophage-shaped class.

THE RULE THAT IS IMPORTED AND NEVER RE-TYPED. Every arm here runs on top of
`region_contest.contest`, called rather than reproduced, and reads its overlap and margin
from `region_contest.production_point()`. Two copies of one decision is how this group of
repos shipped the same shuffle bug twice in two days.

WHY THE LADDER CANNOT VALIDATE ARM C, stated before it was run. Every ladder sequence is a
whole published genome of 1,027 to 97,065 nt carrying many genes, so a corroboration
requirement is nearly free there by construction, while the sequence this tool is pointed at
is a 634 nt contig carrying one. An arm that reads "no sensitivity cost" on the ladder and
removes a class of real short-contig discovery has measured the panel, not the rule. Arm C's
sensitivity test is therefore the LENGTH-STRATIFIED real arm and the withheld genome, and its
ladder column is reported with that sentence beside it.
"""
from __future__ import annotations

import argparse
import collections
import csv
import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))

from loud import Preflight
import provenance
import reference_classes
import region_contest as rc

RULE = Path(__file__).resolve().parent / "false_call_cut.json"

LENGTH_FLOOR = 1500
"""The length split `results/region_contest/` measured the survivor shape against. Reused
rather than re-chosen: a second experiment picking its own split on the same survivors would
be choosing the one that reads best."""


class NoDeclaredArms(RuntimeError):
    """Raised rather than falling back to a built-in set of arms and grids."""


def rule() -> dict:
    if not RULE.exists():
        raise NoDeclaredArms(
            f"{RULE.name} is missing, so this run has no declared arms, grids, decision rule "
            f"or predictions, and would be choosing them after seeing the result. There is "
            f"no default.")
    return json.loads(RULE.read_text())


def arm_grid(arm: str) -> dict:
    return rule()["the_four_arms"][arm]["grid"]


# --------------------------------------------------------------------------- shared helpers
def contig_lengths(path: Path) -> dict[str, int]:
    out: dict[str, int] = {}
    name = None
    with path.open() as h:
        for line in h:
            if line.startswith(">"):
                name = line[1:].split()[0]
                out[name] = 0
            elif name is not None:
                out[name] += len(line.strip())
    return out


def survivors_of(viral: dict, cellular: dict, name: str, *, operating_bitscore: float,
                 overlap: float, margin: float) -> list[dict]:
    """Every region of one contig that survives the contest, via the contest itself."""
    vs = viral.get(name, [])
    if not vs or max(v["bits"] for v in vs) < operating_bitscore:
        return []
    return rc.contest(vs, cellular.get(name, []), overlap=overlap, margin=margin,
                      operating_bitscore=operating_bitscore)["survivors"]


def _non_overlapping(hsps: list[dict]) -> list[dict]:
    """Greedy best-first selection of mutually non-overlapping regions.

    Best-first and not left-to-right: two HSPs of the same gene differing by a frame overlap
    and must count once, and taking the higher-scoring one first is what makes "a second
    region" mean a second piece of evidence rather than a second row.
    """
    chosen: list[dict] = []
    for h in sorted(hsps, key=lambda x: -x["bits"]):
        if all(rc._overlap(h, c) == 0 for c in chosen):
            chosen.append(h)
    return chosen


def viral_best_share(viral: list[dict], cellular: list[dict]) -> float | None:
    """Share of the contig's protein-explained positions whose best explanation is viral.

    The denominator is the UNION of positions any significant HSP covers, from either index -
    not the contig length. A long contig with one short gene would otherwise read a tiny share
    for a reason that is about the unsequenced remainder, which is the length confound
    `results/region_contest/` already caught once in this survivor set.
    """
    best: dict[int, tuple[float, bool]] = {}
    for hsps, is_viral in ((viral, True), (cellular, False)):
        for h in hsps:
            for pos in range(h["qs"], h["qe"] + 1):
                prev = best.get(pos)
                if prev is None or h["bits"] > prev[0]:
                    best[pos] = (h["bits"], is_viral)
    if not best:
        return None
    return sum(1 for _, v in best.values() if v) / len(best)


# ---------------------------------------------------------------------------- arm B: witness
def witness_refuses(call: dict, subject_cellular: dict, *, overlap: float,
                    margin: float) -> dict | None:
    """Whether the viral subject this call names is itself better explained as cellular.

    For the surviving viral HSP against subject S covering S's residues [ss, se], the best
    cellular HSP against S overlapping at least `overlap` of that span is compared with the
    CONTIG's own viral bitscore. If the subject's region is explained by a cellular protein
    at more than `margin` bits above what the contig achieved against the subject, the viral
    index is not supplying evidence of kind at that position and the call is refused.

    WHY THE COMPARISON IS AGAINST THE CONTIG'S BITSCORE and not against some property of S
    alone: a threshold on S alone would be a statement about the reference database, the same
    shape as the global bitscore floor `results/bench_matched/` measured dead. This asks
    whether the cellular explanation of that region beats the viral evidence actually in hand.

    HOW IT COULD BE WRONG, from the declaration: a genuinely viral protein with a deep
    cellular homologue - an RdRp against a cellular polymerase - is refused although the
    contig really is viral. `results/holdout_cascade/` measured Swiss-Prot independently
    removing the withheld virus at 36.6% over 456 aa, so this failure mode is documented as
    real in this repo before the arm was declared.
    """
    s_span = {"qs": call["ss"], "qe": call["se"]}
    span = s_span["qe"] - s_span["qs"] + 1
    rivals = [c for c in subject_cellular.get(call["subject"], [])
              if rc._overlap(s_span, c) >= overlap * span]
    if not rivals:
        return None
    best = max(rivals, key=lambda x: x["bits"])
    if best["bits"] > call["bits"] + margin:
        return {"subject": call["subject"], "contig_viral_bits": call["bits"],
                "subject_cellular_bits": best["bits"], "cellular": best["subject"]}
    return None


# ------------------------------------------------------------------------------ the arm pass
def apply_arms(names, viral, cellular, lengths, subject_cellular, *, operating_bitscore,
               overlap, margin, arms_enabled, conjunction=None) -> dict:
    """Every declared arm over one set of contigs, each on top of the contest, independently.

    Each arm is measured ALONE against the contest baseline. A conjunction is measured as a
    conjunction where the decision rule asks for one, never inferred from the parts: two
    rules that each remove a class can overlap entirely.
    """
    counts = collections.Counter()
    per_arm_lost: dict[str, list[str]] = collections.defaultdict(list)
    baseline_kept: list[str] = []
    shapes = collections.Counter()
    for name in names:
        vs = viral.get(name, [])
        if not vs or max(v["bits"] for v in vs) < operating_bitscore:
            continue
        counts["called_before_the_contest"] += 1
        surv = survivors_of(viral, cellular, name, operating_bitscore=operating_bitscore,
                            overlap=overlap, margin=margin)
        if not surv:
            continue
        counts["called_after_the_contest"] += 1
        baseline_kept.append(name)
        call = max(surv, key=lambda x: x["bits"])
        n = lengths.get(name)
        band = ("unknown" if n is None else
                f"ge{LENGTH_FLOOR}" if n >= LENGTH_FLOOR else f"lt{LENGTH_FLOOR}")
        counts[f"contest_survivors_{band}"] += 1

        if "B" in arms_enabled:
            for bkey, bov, bmargin in _b_points():
                if witness_refuses(call, subject_cellular, overlap=bov,
                                   margin=bmargin) is not None:
                    per_arm_lost[bkey].append(name)
        if "C" in arms_enabled:
            for floor in arm_grid("C_corroboration")["min_nt_for_two_genes"]:
                need = arm_grid("C_corroboration")["n"][0]
                if n is not None and n >= floor and len(_non_overlapping(surv)) < need:
                    per_arm_lost[f"C_corroboration_min{floor}"].append(name)
        if "D" in arms_enabled:
            share = viral_best_share(
                [h for h in vs if h["bits"] >= operating_bitscore], cellular.get(name, []))
            for f in arm_grid("D_dominance")["f"]:
                if share is not None and share < f:
                    per_arm_lost[f"D_dominance_f{f}"].append(name)
            # Labelled by the bucket's UPPER bound. A label naming the lower bound reads as
            # "share at least X" and would be the opposite of what it counts.
            shapes[("share_is_not_measurable" if share is None else
                    f"share_under_{min(x for x in [0.25, 0.5, 0.75, 1.01] if share < x)}"
                    )] += 1

    # Every declared arm gets a row even where it removed nothing. CLAUDE.md's census rule:
    # an arm that removed nothing and an arm that never ran look identical in a table that
    # only lists what fired, and on a POSITIVE control "removed nothing" is the result.
    for key in _arm_keys(arms_enabled):
        if key != "contest":
            per_arm_lost.setdefault(key, [])
    if conjunction:
        missing = [k for k in conjunction if k not in per_arm_lost]
        if missing:
            raise SystemExit(
                f"--conjunction names {missing}, which are not arms this run measured: "
                f"{sorted(per_arm_lost)}. A conjunction over an arm that did not run would "
                f"read as that arm removing nothing.")
        union = sorted({n for k in conjunction for n in per_arm_lost[k]})
        per_arm_lost["+".join(conjunction)] = union

    asked = len(names)
    out = {
        "asked": asked,
        "called_before_the_contest": counts["called_before_the_contest"],
        "contest_baseline_called": counts["called_after_the_contest"],
        "contest_baseline_rate": (round(counts["called_after_the_contest"] / asked, 6)
                                  if asked else None),
        "contest_survivors_by_length": {
            k: counts[k] for k in sorted(counts) if k.startswith("contest_survivors_")},
        "viral_best_share_census": dict(shapes),
        "arms": {},
    }
    for arm, lost in sorted(per_arm_lost.items()):
        after = counts["called_after_the_contest"] - len(lost)
        out["arms"][arm] = {
            "removed": len(lost),
            "called_after": after,
            "rate_after": round(after / asked, 6) if asked else None,
            "removed_by_length": {
                b_: sum(1 for x in lost
                        if (lengths.get(x) is not None) and
                        ((lengths[x] >= LENGTH_FLOOR) == (b_ == f"ge{LENGTH_FLOOR}")))
                for b_ in (f"ge{LENGTH_FLOOR}", f"lt{LENGTH_FLOOR}")},
            "lost": sorted(lost),
        }
    out["baseline_kept"] = sorted(baseline_kept)
    return out


def ladder_arms(rows, viral, cellular, subject_cellular, lengths, *, operating_bitscore,
                overlap, margin, arms_enabled, conjunction=None) -> dict:
    """Retention per rung, per arm, SPLIT BY NUCLEIC-ACID TYPE.

    The split is not decoration. `results/bench_matched/` measured that the entire margin over
    the published tools is an RNA margin, so an arm that keeps the DNA genomes and loses the
    RNA ones has taken the whole result while leaving the aggregate looking survivable.
    """
    import matched_specificity as msp
    types = msp.genome_types()
    agg: dict[str, dict[str, list[bool]]] = collections.defaultdict(
        lambda: collections.defaultdict(list))
    keys = _arm_keys(arms_enabled)
    for row in rows:
        key = ("shuffled" if row["arm"] == "shuffled"
               else f"r{int(float(row['rate']) * 100):02d}")
        name = row["name"]
        acc = msp.genome_of(name)
        if acc not in types:
            raise msp.UnknownPanelGenome(
                f"{acc!r} is not declared in panel_genomes.json, so this rung cannot be "
                f"split by nucleic-acid type and the aggregate would hide which kind of "
                f"virus an arm rejected - which is the whole question.")
        t = types[acc]
        surv = survivors_of(viral, cellular, name, operating_bitscore=operating_bitscore,
                            overlap=overlap, margin=margin)
        # An arm cannot keep what the contest already dropped, so every arm reads False on a
        # rung sequence the contest lost. Leaving it out of the arm's denominator instead
        # would make each arm's retention a rate over a different population - the hit-only
        # denominator defect, one level in.
        states = {k: False for k in keys}
        if conjunction:
            states["+".join(conjunction)] = False
        if surv:
            states["contest"] = True
            call = max(surv, key=lambda x: x["bits"])
            if "B" in arms_enabled:
                for bkey, bov, bmargin in _b_points():
                    states[bkey] = witness_refuses(
                        call, subject_cellular, overlap=bov, margin=bmargin) is None
            if "C" in arms_enabled:
                n = lengths.get(name)
                need = arm_grid("C_corroboration")["n"][0]
                regions = len(_non_overlapping(surv))
                for floor in arm_grid("C_corroboration")["min_nt_for_two_genes"]:
                    states[f"C_corroboration_min{floor}"] = not (
                        n is not None and n >= floor and regions < need)
            if "D" in arms_enabled:
                share = viral_best_share(
                    [h for h in viral.get(name, []) if h["bits"] >= operating_bitscore],
                    cellular.get(name, []))
                for f in arm_grid("D_dominance")["f"]:
                    states[f"D_dominance_f{f}"] = share is not None and share >= f
        if conjunction:
            states["+".join(conjunction)] = all(states[k] for k in conjunction)
        for arm, ok in states.items():
            for bucket in ("all", t):
                agg[key][f"{arm}|{bucket}"].append(bool(ok))
    out = {}
    for key, d in sorted(agg.items()):
        e: dict[str, dict] = {}
        for k, vals in sorted(d.items()):
            arm, bucket = k.split("|")
            e.setdefault(arm, {})[f"sequences_{bucket}"] = len(vals)
            e[arm][f"percent_{bucket}"] = round(100 * sum(vals) / len(vals), 1)
        out[key] = e
    return out


def _b_points() -> list[tuple[str, float, float]]:
    """(key, overlap, margin_bits) for every point of arm B's DECLARED grid.

    The production point keeps the bare name `B_subject_witness`: it is the only point the
    decision rule can ship, and it is the one the report and the tripwire test read. The
    other declared margins are measured and reported beside it rather than left undone - a
    grid point that was declared and never run is a measurement the declaration promised
    and the report cannot account for, which is the same defect as an arm that removed
    nothing being left out of a table.

    Raising the margin makes the witness MORE permissive, not less: it refuses only where
    the subject's cellular explanation beats the contig's own viral bitscore by more than
    the margin. So these points cut less than the production point, and how much less is
    the sensitivity of the cut to the one knob the arm has.
    """
    g = arm_grid("B_subject_witness")
    prod = g["production_point"]
    po, pm = float(prod["overlap"]), float(prod["margin_bits"])
    out = [("B_subject_witness", po, pm)]
    for ov in g["overlap"]:
        for m in g["margin_bits"]:
            if (float(ov), float(m)) != (po, pm):
                out.append((f"B_subject_witness_overlap{ov}_margin{m}",
                            float(ov), float(m)))
    return out


def _arm_keys(arms_enabled) -> list[str]:
    keys = ["contest"]
    if "B" in arms_enabled:
        keys += [k for k, _, _ in _b_points()]
    if "C" in arms_enabled:
        keys += [f"C_corroboration_min{f}"
                 for f in arm_grid("C_corroboration")["min_nt_for_two_genes"]]
    if "D" in arms_enabled:
        keys += [f"D_dominance_f{f}" for f in arm_grid("D_dominance")["f"]]
    return keys


# ------------------------------------------------------------------------------------- main
def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--viral-hits", action="append", default=[], metavar="ARM=PATH")
    ap.add_argument("--cellular-hits", action="append", default=[], metavar="ARM=PATH")
    ap.add_argument("--arm-fasta", action="append", default=[], metavar="ARM=PATH",
                    help="the arm's FASTA, for contig lengths. Required: every arm here is "
                         "reported length-stratified, because the uncontrolled survivor "
                         "figure was measured four-fold wrong in the flattering direction")
    ap.add_argument("--members", type=Path, required=True)
    ap.add_argument("--cellular-index", required=True)
    ap.add_argument("--viral-index", default="viral")
    ap.add_argument("--subject-cellular-hits", type=Path,
                    help="the implicated VIRAL SUBJECT proteins searched against the "
                         "cellular comparator (blastp). Arm B is skipped without it rather "
                         "than reported as finding nothing: an empty table and a search that "
                         "never ran look identical")
    ap.add_argument("--panel-rows", type=Path)
    ap.add_argument("--panel-viral-hits", type=Path)
    ap.add_argument("--panel-cellular-hits", type=Path)
    ap.add_argument("--panel-fasta", type=Path)
    ap.add_argument("--heldout-viral-hits", type=Path)
    ap.add_argument("--holdout-viral-hits", type=Path)
    ap.add_argument("--holdout-cellular-hits", type=Path)
    ap.add_argument("--holdout-fasta", type=Path)
    ap.add_argument("--conjunction", default=None,
                    help="comma-separated arm keys to report as one rule, e.g. "
                         "'B_subject_witness,D_dominance_f0.75'. The decision rule in the "
                         "declaration asks for a conjunction to be MEASURED rather than "
                         "inferred from the parts; it is computed as the union of the arms' "
                         "own per-contig refusals, which is the conjunction exactly - two "
                         "arms that remove the same class overlap in that union and the rate "
                         "accounts for it. Multiplying two rates would not.")
    ap.add_argument("--arms", default="B,C,D",
                    help="which declared arms to run. A needs no code: it is this script "
                         "with --cellular-hits pointing at the wide comparator")
    ap.add_argument("--operating-bitscore", type=float, default=50.0)
    ap.add_argument("--seed", type=int, default=1)
    ap.add_argument("--out", type=Path, required=True)
    ap.add_argument("--preflight", action="store_true")
    args = ap.parse_args()

    pre = Preflight("false_call_cut.py")
    pre.require(RULE.exists(), f"the declared arms {RULE.name} must exist; there is no "
                               f"built-in grid and arms chosen after the result are not arms")
    for flag, name, must_be_viral in (("--viral-index", args.viral_index, True),
                                      ("--cellular-index", args.cellular_index, False)):
        try:
            cls = reference_classes.reference_class(name)
        except reference_classes.UnknownReference as exc:
            pre.require(False, str(exc))
            continue
        is_viral = cls in reference_classes.VIRAL_CLASSES
        pre.require(is_viral == must_be_viral,
                    f"{flag} {name!r} is declared {cls!r}: the contest and every arm on top "
                    f"of it would be virus-against-virus and whichever index held the nearer "
                    f"relative would decide, which reads as a working rule on background "
                    f"while silently rejecting divergent viruses"
                    if not must_be_viral else
                    f"{flag} {name!r} is declared {cls!r}, not viral, so a hit against it is "
                    f"not evidence of kind")
    pre.done(args.preflight)

    arms_enabled = {a.strip() for a in args.arms.split(",") if a.strip()}
    conjunction = ([a.strip() for a in args.conjunction.split(",") if a.strip()]
                   if args.conjunction else None)
    if "B" in arms_enabled and not args.subject_cellular_hits:
        arms_enabled.discard("B")
        skipped_b = ("skipped: --subject-cellular-hits was not given, so the viral subjects "
                     "were never searched against the cellular comparator. Recorded as a "
                     "refusal rather than as an arm that removed nothing, because an empty "
                     "table and a search that never ran look identical.")
    else:
        skipped_b = None

    def split(specs):
        out = {}
        for s in specs:
            arm, _, path = str(s).partition("=")
            out[arm] = Path(path)
        return out

    viral_paths, cellular_paths = split(args.viral_hits), split(args.cellular_hits)
    fasta_paths = split(args.arm_fasta)
    overlap, margin = rc.production_point()
    subject_cellular = (rc.read_hsps(args.subject_cellular_hits, program="diamond_blastp")
                        if args.subject_cellular_hits else {})
    args.out.mkdir(parents=True, exist_ok=True)

    arms_out = {}
    for arm in sorted(viral_paths):
        mem = args.members / f"members_{arm}.txt"
        if not mem.exists():
            raise SystemExit(
                f"arm {arm!r} has no members_{arm}.txt in {args.members}: a rate over a "
                f"denominator nobody wrote is the hit-only denominator defect")
        if arm not in fasta_paths:
            raise SystemExit(
                f"arm {arm!r} has no --arm-fasta, so contig lengths are unknown and every "
                f"figure here would be reported without the length stratification that "
                f"decides how to read it")
        names = [l.strip() for l in mem.read_text().splitlines() if l.strip()]
        e = apply_arms(names, rc.read_hsps(viral_paths[arm]),
                       rc.read_hsps(cellular_paths[arm]),
                       contig_lengths(fasta_paths[arm]), subject_cellular,
                       operating_bitscore=args.operating_bitscore,
                       overlap=overlap, margin=margin, arms_enabled=arms_enabled,
                       conjunction=conjunction)
        for which in ("baseline_kept",):
            (args.out / f"{arm}_{which}.txt").write_text("\n".join(e.pop(which)) + "\n")
        for a, d in e["arms"].items():
            (args.out / f"{arm}_{a}_lost.txt").write_text("\n".join(d.pop("lost")) + "\n")
        arms_out[arm] = e

    panel = {}
    if args.panel_rows and args.panel_viral_hits and args.panel_cellular_hits:
        rows = list(csv.DictReader(args.panel_rows.open(), delimiter="\t"))
        plen = contig_lengths(args.panel_fasta) if args.panel_fasta else {}
        panel["in_index"] = ladder_arms(
            rows, rc.read_hsps(args.panel_viral_hits),
            rc.read_hsps(args.panel_cellular_hits), subject_cellular, plen,
            operating_bitscore=args.operating_bitscore, overlap=overlap, margin=margin,
            arms_enabled=arms_enabled, conjunction=conjunction)
        if args.heldout_viral_hits:
            panel["heldout_index"] = ladder_arms(
                rows, rc.read_hsps(args.heldout_viral_hits),
                rc.read_hsps(args.panel_cellular_hits), subject_cellular, plen,
                operating_bitscore=args.operating_bitscore, overlap=overlap, margin=margin,
                arms_enabled=arms_enabled, conjunction=conjunction)

    holdout = {"state": "not supplied"}
    if args.holdout_viral_hits and args.holdout_cellular_hits:
        hv = rc.read_hsps(args.holdout_viral_hits)
        hc = rc.read_hsps(args.holdout_cellular_hits)
        hl = contig_lengths(args.holdout_fasta) if args.holdout_fasta else {}
        holdout = {}
        for name in sorted(hv):
            surv = survivors_of(hv, hc, name, operating_bitscore=args.operating_bitscore,
                                overlap=overlap, margin=margin)
            rec = {"contig_nt": hl.get(name), "contest_kept": bool(surv)}
            if surv:
                call = max(surv, key=lambda x: x["bits"])
                rec["call"] = {k: call[k] for k in
                               ("subject", "pident", "aln", "bits", "qs", "qe", "ss", "se")}
                rec["surviving_regions"] = len(_non_overlapping(surv))
                rec["viral_best_share"] = viral_best_share(
                    [h for h in hv[name] if h["bits"] >= args.operating_bitscore],
                    hc.get(name, []))
                # Every arm's verdict on the kill switch, written out rather than left to be
                # derived from the two fields above: an arm that rejects the withheld genome
                # is a negative result whatever the background arms say, and that has to be
                # readable without a reader recomputing the rule.
                if "C" in arms_enabled:
                    need = arm_grid("C_corroboration")["n"][0]
                    for floor in arm_grid("C_corroboration")["min_nt_for_two_genes"]:
                        n = rec["contig_nt"]
                        rec[f"C_corroboration_min{floor}_kept"] = not (
                            n is not None and n >= floor
                            and rec["surviving_regions"] < need)
                if "D" in arms_enabled:
                    for f in arm_grid("D_dominance")["f"]:
                        rec[f"D_dominance_f{f}_kept"] = (
                            rec["viral_best_share"] is not None
                            and rec["viral_best_share"] >= f)
                if "B" in arms_enabled:
                    for bkey, bov, bmargin in _b_points():
                        w = witness_refuses(call, subject_cellular, overlap=bov,
                                            margin=bmargin)
                        rec[f"{bkey}_kept"] = w is None
                        if bkey == "B_subject_witness":
                            # Why it was refused, for the production point only: the string
                            # names the cellular subject that outscored the call, which is
                            # the thing a reader needs when the kill switch trips.
                            rec["B_why"] = w
            holdout[name] = rec

    manifest = {
        "script": "experiments/false_call_cut.py",
        **provenance.provenance(__file__),
        "seed": args.seed,
        "operating_bitscore": args.operating_bitscore,
        "significance": rc.SIGNIFICANCE,
        "viral_index": args.viral_index,
        "cellular_index": args.cellular_index,
        "contest_point": {"overlap": overlap, "margin_bits": margin,
                          "from": "region_contest.production_point(), imported rather than "
                                  "retyped"},
        "arms_run": sorted(arms_enabled),
        "conjunction": conjunction,
        "how_the_conjunction_is_computed": (
            "the UNION of the named arms' own per-contig refusals, which is the conjunction "
            "exactly: a contig the conjunction keeps is one every named arm keeps, and two "
            "arms removing the same contig are counted once. Multiplying two rates would "
            "assume independence that nothing here measured."),
        "arm_B_state": skipped_b,
        "length_floor": LENGTH_FLOOR,
        "declared_arms": rule(),
        "declared_arms_sha256": provenance._sha(RULE),
        "region_contest_declaration_sha256": provenance._sha(rc.RULE),
        "arms": arms_out,
        "panel": panel,
        "holdout": holdout,
        "how_to_read_arm_C": rule()["the_four_arms"]["C_corroboration"][
            "the_prediction_that_makes_this_arm_honest"],
        "how_to_read_arm_D": rule()["the_four_arms"]["D_dominance"][
            "what_it_will_do_and_why_that_is_the_problem"],
    }
    out = args.out / f"false_call_cut_s{args.seed}.json"
    out.write_text(json.dumps(manifest, indent=2, sort_keys=True) + "\n")
    print(json.dumps({"wrote": str(out), "cellular_index": args.cellular_index,
                      "arms": {a: {"contest_baseline_rate": e["contest_baseline_rate"],
                                   **{k: d["rate_after"] for k, d in e["arms"].items()}}
                               for a, e in arms_out.items()}}, indent=2))


if __name__ == "__main__":
    main()
