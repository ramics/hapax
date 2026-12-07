#!/usr/bin/env python3
"""Ask which index explains a region, instead of how good the viral hit is.

WHY THIS EXPERIMENT EXISTS. `results/bench_matched/` measured the protein tier's viral route
firing on 1,235 of 7,046 real contigs Kraken2 placed outside Viruses - 17.53% against
geNomad's 0.16% - and established that no point on a 6x10 bitscore-by-coverage grid reaches
any competitor's rate, because tightening a global floor costs ladder retention faster than
it buys specificity: a distant real virus and a shared protein domain sit at the same
identity. The census here says why. For 92.5% of those calls a CELLULAR protein explains the
same region of the same contig better, at a median bitscore margin of 109. That is not a
threshold being too low; it is a question the run never asked, whose answer was already in
its own evidence table.

THE RULE AND ITS GRID ARE PRE-DECLARED in `experiments/region_contest.json`, written before
the panel or the ladder had been measured under the rule at all, together with the ways the
rule could be wrong and the list of things that must be measured for it to be reportable.
This module reads that file and raises rather than carrying a default, same as
`library_facts.py`: a rule whose threshold is decided after the result is not a rule.

THE CELLULAR COMPARATOR MUST BE THE CONTROLLED INDEX. Swiss-Prot as shipped is 3.14% viral
and on twelve known viral genomes 5,982 of 5,982 of its significant rows hit one of those
entries, so comparing against it would be virus-against-virus on exactly the material the
rule must not reject. `reference_classes.py` is consulted for the class, and a comparator
declared `viral` is refused.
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
import search_hits

RULE = Path(__file__).resolve().parent / "region_contest.json"

#: The one significance floor, applied identically to both sides. A floor applied to one
#: index and not the other is a bias statement dressed as a comparison.
SIGNIFICANCE = 1e-5


class NoDeclaredRule(RuntimeError):
    """Raised rather than falling back to a built-in grid."""


class ComparatorIsViral(ValueError):
    """Raised when the cellular side of the contest is a viral index.

    The contest would then be virus-against-virus and whichever index happened to hold the
    nearer relative would decide every call, which reads as a working rule on background and
    silently rejects divergent viruses.
    """


def rule() -> dict:
    if not RULE.exists():
        raise NoDeclaredRule(
            f"{RULE.name} is missing, so this run has no declared rule or grid and would be "
            f"choosing its own operating point after seeing the result. There is no default.")
    return json.loads(RULE.read_text())


def grid() -> list[tuple[float, float]]:
    g = rule()["grid"]
    return [(o, m) for o in g["overlap"] for m in g["margin_bits"]]


def production_point() -> tuple[float, float]:
    p = rule()["grid"]["production_point"]
    return float(p["overlap"]), float(p["margin_bits"])


def read_hsps(path: Path, *, program: str = "diamond_blastx",
              significance: float = SIGNIFICANCE) -> dict:
    """Every significant HSP per query, with its query-coordinate span.

    Spans come from `qstart`/`qend` only. `length` is the alignment column count and includes
    gaps, so using it as a span overstates the region and would let a short gapped hit
    contest a long one - the same defect `viral_share.py` records.

    `significance` DEFAULTS TO THE MODULE CONSTANT AND EXISTS BECAUSE THAT CONSTANT IS AN
    OPERATING POINT NOBODY WAS REPORTING. `results/rna_all/` set out to sweep the operating
    bitscore and found the sweep saturating below about 40 bits: this filter runs BEFORE any
    bitscore floor, so on that library the E-value and not the bitscore was the binding floor,
    and every "operating bitscore 50" in this repo is conditional on an E-value of 1e-5 that
    no table carries. The parameter is here so a caller can sweep it rather than re-type this
    parser - the convention that search-output parsing is imported, never copied. Every
    existing caller passes nothing and gets exactly the previous behaviour; a caller that
    passes a value must report it beside any number it produces.
    """
    out: dict[str, list[dict]] = collections.defaultdict(list)
    for row in search_hits.read_hits(path, program=program):
        if float(row["evalue"]) > significance:
            continue
        qs, qe = int(row["qstart"]), int(row["qend"])
        ss, se = int(row["sstart"]), int(row["send"])
        out[row["qseqid"]].append({
            "subject": row["sseqid"], "pident": float(row["pident"]),
            "aln": int(row["length"]), "evalue": float(row["evalue"]),
            "bits": float(row["bitscore"]),
            "qs": min(qs, qe), "qe": max(qs, qe),
            # The SUBJECT span of the same HSP, normalised the same way. Carried because
            # `false_call_cut.py`'s witness arm asks the contest's question one level up -
            # whether a cellular protein explains the region OF THE REFERENCE that this
            # contig matched - and on a 634 nt median contig that is where the length to
            # answer it lives. Nothing in the contest itself reads these two keys.
            "ss": min(ss, se), "se": max(ss, se),
        })
    return out


def _overlap(a: dict, b: dict) -> int:
    return max(0, min(a["qe"], b["qe"]) - max(a["qs"], b["qs"]) + 1)


def contest(viral: list[dict], cellular: list[dict], *, overlap: float, margin: float,
            operating_bitscore: float) -> dict:
    """Apply the rule to one contig. Returns the surviving call and why, or None with a reason.

    The three strata are kept apart rather than pooled, because they mean different things:
    a region no cellular protein touches, a region the viral hit wins, and a region a cellular
    protein explains better are three different claims and only the third is the defect being
    removed.
    """
    survivors = []
    strata = collections.Counter()
    for v in viral:
        if v["bits"] < operating_bitscore:
            continue
        span = v["qe"] - v["qs"] + 1
        if span <= 0:
            # A reversed span makes `overlap * span` negative, so `max(0, ...) >= negative`
            # is true for EVERY rival and a cellular hit at the far end of the contig
            # silently removes the call. `read_hsps` normalises minus-strand coordinates, so
            # this cannot arise from a search table - but a caller that builds HSPs by hand
            # would get a confidently wrong answer, which is the shape of defect this repo
            # keeps finding. Refuse rather than normalise here: a span this function cannot
            # trust means the caller's coordinates mean something other than it assumes.
            raise ValueError(
                f"HSP {v.get('subject')!r} has qs={v['qs']} > qe={v['qe']}, so its span is "
                f"{span}. Normalise minus-strand coordinates before the contest "
                f"(read_hsps does); a negative span makes every rival overlap.")
        rivals = [c for c in cellular if _overlap(v, c) >= overlap * span]
        if not rivals:
            strata["no_cellular_hit_over_the_region"] += 1
            survivors.append(v)
            continue
        best = max(rivals, key=lambda x: x["bits"])
        if v["bits"] > best["bits"] + margin:
            strata["viral_hit_wins_its_region"] += 1
            survivors.append(dict(v, rival_bits=best["bits"], rival=best["subject"]))
        else:
            strata["cellular_hit_explains_the_region_better"] += 1
    call = max(survivors, key=lambda x: x["bits"]) if survivors else None
    # `survivors` is every region that passed, not just the best one. The per-contig call is
    # the best of them, as before; the list is returned because an arm asking for a SECOND
    # surviving region (`false_call_cut.py`'s corroboration arm) must not re-derive the rule
    # to find them - the repo's own rule that a control or a shared decision is imported and
    # never re-typed.
    return {"call": call, "strata": strata, "survivors": survivors}


def apply_arm(names, viral, cellular, *, overlap, margin, operating_bitscore) -> dict:
    """The rule over one arm, with the denominator as what was ASKED."""
    called_before = called_after = 0
    strata = collections.Counter()
    kept, lost = [], []
    for name in names:
        vs = viral.get(name, [])
        if not vs or max(v["bits"] for v in vs) < operating_bitscore:
            continue
        called_before += 1
        r = contest(vs, cellular.get(name, []), overlap=overlap, margin=margin,
                    operating_bitscore=operating_bitscore)
        strata.update(r["strata"])
        if r["call"] is not None:
            called_after += 1
            kept.append(name)
        else:
            lost.append(name)
    asked = len(names)
    return {
        "asked": asked,
        "called_before": called_before,
        "called_after": called_after,
        "rate_before": round(called_before / asked, 6) if asked else None,
        "rate_after": round(called_after / asked, 6) if asked else None,
        "removed": called_before - called_after,
        "hsp_strata": dict(strata),
        "kept": sorted(kept),
        "lost": sorted(lost),
    }


def ladder(rows: list[dict], viral, cellular, *, overlap, margin, operating_bitscore,
           types: dict | None = None) -> dict:
    """Retention per rung, before and after, SPLIT BY NUCLEIC-ACID TYPE.

    The split is not optional here. `results/bench_matched/` measured that the whole margin
    over the published tools is an RNA margin - geNomad keeps 93.3% of the DNA genomes and
    35.6% of the RNA at r20 - so a rule that keeps the DNA genomes and loses the RNA ones has
    taken the entire result while leaving the aggregate looking survivable.
    """
    import matched_specificity as msp
    types = msp.genome_types() if types is None else types
    agg: dict[str, dict[str, list[bool]]] = collections.defaultdict(
        lambda: collections.defaultdict(list))
    for row in rows:
        key = ("shuffled" if row["arm"] == "shuffled"
               else f"r{int(float(row['rate']) * 100):02d}")
        name = row["name"]
        acc = msp.genome_of(name)
        if acc not in types:
            raise msp.UnknownPanelGenome(
                f"{acc!r} is not declared in panel_genomes.json, so this rung cannot be split "
                f"by nucleic-acid type and the aggregate would hide which kind of virus the "
                f"rule rejected - which is the whole question.")
        t = types[acc]
        vs = viral.get(name, [])
        before = bool(vs) and max((v["bits"] for v in vs), default=0) >= operating_bitscore
        after = before and contest(vs, cellular.get(name, []), overlap=overlap, margin=margin,
                                   operating_bitscore=operating_bitscore)["call"] is not None
        for bucket in ("all", t):
            agg[key][f"{bucket}_before"].append(before)
            agg[key][f"{bucket}_after"].append(after)
    out = {}
    for key, d in sorted(agg.items()):
        e = {}
        for bucket in ("all", "RNA", "DNA"):
            b, a = d.get(f"{bucket}_before"), d.get(f"{bucket}_after")
            if not b:
                continue
            tag = "" if bucket == "all" else f"_{bucket}"
            e[f"sequences{tag}"] = len(b)
            e[f"percent_before{tag}"] = round(100 * sum(b) / len(b), 1)
            e[f"percent_after{tag}"] = round(100 * sum(a) / len(a), 1)
        out[key] = e
    return out


def survivor_shape(kept: list[str], viral: dict, cellular: dict, lengths: dict, *,
                   operating_bitscore: float, length_floor: int = 1500) -> dict:
    """What the calls that SURVIVE the contest look like, with the length control that decides it.

    WHY. The rule removes regions a cellular protein explains better; it cannot say whether
    what is left is a genuine prophage-borne call or an error, and both reports name that as
    open. A weak proxy is available from data already in hand: a contig that carries
    significant cellular protein OUTSIDE the called region is shaped like a host contig with a
    viral island, where a contig whose only protein content is the called region is not a host
    contig at all.

    THE LENGTH CONTROL IS THE MEASUREMENT, NOT A CAVEAT. The surviving calls sit on a median
    634 nt contig, and on 634 nt there is not room for a host gene AND a viral island - so the
    proxy cannot fire for reasons of length rather than biology. Read uncontrolled it says
    24.5% of survivors are prophage-shaped. Split at 1,500 nt it says **57.7% above and 14.3%
    below**, a four-fold difference in the same direction as contig length. The uncontrolled
    number is a confound and is reported only beside the split.

    This is a SHAPE, not a prophage call. `cellular protein elsewhere on the contig` is
    consistent with a prophage, with a chimaera, and with two genes of one organism that the
    viral index happens to recognise one of. Naming it would need an index of prophage
    regions, which does not exist here.
    """
    buckets: dict[str, collections.Counter] = {
        "all": collections.Counter(),
        f"ge{length_floor}": collections.Counter(),
        f"lt{length_floor}": collections.Counter(),
    }
    for name in kept:
        vs = [h for h in viral.get(name, []) if h["bits"] >= operating_bitscore]
        if not vs:
            continue
        best = max(vs, key=lambda h: h["bits"])
        rivals = cellular.get(name, [])
        outside = [r for r in rivals if _overlap(best, r) == 0]
        if outside:
            shape = "prophage_shaped: cellular protein outside the called region"
        elif rivals:
            shape = "cellular protein only inside or overlapping the region"
        else:
            shape = "no cellular protein anywhere on the contig"
        n = lengths.get(name)
        for key in ("all", (f"ge{length_floor}" if n is not None and n >= length_floor
                            else f"lt{length_floor}")):
            buckets[key][shape] += 1
    out = {}
    for key, cnt in buckets.items():
        total = sum(cnt.values())
        out[key] = {"contigs": total,
                    "shapes": dict(cnt),
                    "percent": {k: round(100 * x / total, 1) for k, x in cnt.items()}
                    if total else {}}
    out["what_this_is_not"] = (
        "a prophage call. 'cellular protein elsewhere on the contig' is equally consistent "
        "with a prophage, a chimaera, and two genes of one organism of which the viral index "
        "recognises one. Naming it needs an index of prophage regions, which does not exist "
        "here.")
    out["why_the_split_is_the_result"] = (
        f"The uncontrolled figure is dominated by contig length: on the median surviving "
        f"contig there is not room for a host gene AND a viral island, so the proxy cannot "
        f"fire for reasons of length rather than biology. Read the {length_floor} nt split, "
        f"not the 'all' row.")
    return out


def _control_arm_sentence(index: str | None) -> str:
    """Why the control arm exists, naming the comparator THIS run used.

    This sentence named Swiss-Prot unconditionally, which was true of every run that
    existed when it was written and became a false claim sitting beside a real number the
    first time a second comparator was controlled - `results/false_call_cut/` arm A, whose
    control is unfiltered UniRef50, not Swiss-Prot. CLAUDE.md applies the
    generated-from-committed-files rule to figures; the claims beside the numbers are
    usually larger, so this one is assembled from the index the run was given.

    It also no longer asserts that the control DID cost sensitivity. Whether it did is in
    `uncontrolled_comparator` per rung, and a manifest that states the outcome of a
    measurement it is reporting is a bias statement dressed as provenance.
    """
    if index is None:
        return ("No control arm was run: neither --control-cellular-hits nor "
                "--panel-control-cellular-hits was given, so nothing here shows the rule "
                "is capable of rejecting a genuine virus.")
    what = ("Swiss-Prot as shipped, 3.14% viral by entry"
            if index == "sprot" else
            "the viral material the controlled comparator removed, put back")
    return (f"The uncontrolled comparator is `{index}` - {what}. On the panel it must be "
            f"ABLE to cost sensitivity, and what it cost is reported per rung under "
            f"`uncontrolled_comparator`: that is the evidence the contest can reject a "
            f"genuine virus, so a controlled arm's zero cost is a property of the "
            f"comparator rather than a rule that never fires. A zero cost with no arm that "
            f"can produce a non-zero one is not a measurement.")


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--viral-hits", action="append", default=[], metavar="ARM=PATH")
    ap.add_argument("--cellular-hits", action="append", default=[], metavar="ARM=PATH")
    ap.add_argument("--control-cellular-hits", action="append", default=[],
                    metavar="ARM=PATH",
                    help="The SAME arms searched against the UNCONTROLLED comparator "
                         "(Swiss-Prot as shipped). This is the arm that makes the rule's "
                         "zero sensitivity cost able to fail: if the contest machinery "
                         "cannot reject a panel sequence under any comparator, a zero cost "
                         "is a dead code path rather than a finding. Measured, it rejects "
                         "58% of the panel at r20, so it fires.")
    ap.add_argument("--control-cellular-index", default="sprot")
    ap.add_argument("--panel-control-cellular-hits", type=Path)
    ap.add_argument("--viral-index", default="viral")
    ap.add_argument("--cellular-index", default="sprot_nonviral")
    ap.add_argument("--members", type=Path, help="directory of members_<arm>.txt")
    ap.add_argument("--panel-rows", type=Path)
    ap.add_argument("--panel-viral-hits", type=Path)
    ap.add_argument("--panel-cellular-hits", type=Path)
    ap.add_argument("--heldout-viral-hits", type=Path)
    ap.add_argument("--arm-fasta", action="append", default=[], metavar="ARM=PATH",
                    help="The arm's FASTA, for contig lengths. Without it the surviving "
                         "calls' shape census is skipped rather than reported without its "
                         "length control, because the uncontrolled figure is four-fold wrong "
                         "in a known direction.")
    ap.add_argument("--operating-bitscore", type=float, default=50.0)
    ap.add_argument("--seed", type=int, default=1)
    ap.add_argument("--out", type=Path, required=True)
    ap.add_argument("--preflight", action="store_true")
    args = ap.parse_args()
    args.viral_hits = [str(p) for p in args.viral_hits]

    pre = Preflight("region_contest.py")
    pre.require(RULE.exists(), f"the declared rule {RULE.name} must exist; there is no "
                               f"built-in grid and a rule chosen after the result is not a "
                               f"rule")
    def declared(flag: str, name: str, *, must_be_viral: bool):
        """Resolve one index's class at preflight, or refuse. Never guess: an index silently
        treated as background is how the holdout virus was lost."""
        try:
            cls = reference_classes.reference_class(name)
        except reference_classes.UnknownReference as exc:
            pre.require(False, str(exc))
            return
        is_viral = cls in reference_classes.VIRAL_CLASSES
        if must_be_viral:
            pre.require(is_viral, f"{flag} {name!r} is declared {cls!r}, not viral, so a hit "
                                  f"against it is not evidence of kind and cannot be the "
                                  f"viral side of the contest")
        else:
            pre.require(not is_viral,
                        f"{flag} {name!r} is declared {cls!r}: the contest would be "
                        f"virus-against-virus and whichever index held the nearer relative "
                        f"would decide every call, which reads as a working rule on "
                        f"background while silently rejecting divergent viruses")

    declared("--viral-index", args.viral_index, must_be_viral=True)
    declared("--cellular-index", args.cellular_index, must_be_viral=False)
    if args.control_cellular_hits or args.panel_control_cellular_hits:
        declared("--control-cellular-index", args.control_cellular_index,
                 must_be_viral=False)
    pre.done(args.preflight)

    def split(specs):
        out = {}
        for s in specs:
            arm, _, path = str(s).partition("=")
            out[arm] = Path(path)
        return out

    viral_paths = split(args.viral_hits)
    cellular_paths = split(args.cellular_hits)
    control_paths = split(args.control_cellular_hits)
    fasta_paths = split(args.arm_fasta)

    def contig_lengths(path: Path) -> dict:
        out, name = {}, None
        with path.open() as h:
            for line in h:
                if line.startswith(">"):
                    name = line[1:].split()[0]
                    out[name] = 0
                elif name is not None:
                    out[name] += len(line.strip())
        return out
    args.out.mkdir(parents=True, exist_ok=True)

    arms = {}
    if args.members:
        for arm in sorted(viral_paths):
            mem = args.members / f"members_{arm}.txt"
            if not mem.exists():
                raise SystemExit(
                    f"arm {arm!r} has no members_{arm}.txt in {args.members}: a rate over a "
                    f"denominator nobody wrote is the hit-only denominator defect")
            names = [l.strip() for l in mem.read_text().splitlines() if l.strip()]
            v = read_hsps(viral_paths[arm])
            c = read_hsps(cellular_paths[arm])
            ctl = (read_hsps(control_paths[arm]) if arm in control_paths else None)
            arms[arm] = {}
            for overlap, margin in grid():
                key = f"overlap{overlap}_margin{margin:g}"
                e = apply_arm(names, v, c, overlap=overlap, margin=margin,
                              operating_bitscore=args.operating_bitscore)
                if ctl is not None:
                    u = apply_arm(names, v, ctl, overlap=overlap, margin=margin,
                                  operating_bitscore=args.operating_bitscore)
                    for which in ("kept", "lost"):
                        u.pop(which)
                    e["uncontrolled_comparator"] = u
                e["is_production_point"] = (overlap, margin) == production_point()
                # The name lists are the evidence but not the report; keep them out of the
                # manifest and write them beside it.
                kept_names = e["kept"]
                for which in ("kept", "lost"):
                    (args.out / f"{arm}_{key}_{which}.txt").write_text(
                        "\n".join(e.pop(which)) + "\n")
                if arm in fasta_paths:
                    e["surviving_call_shape"] = survivor_shape(
                        kept_names, v, c, contig_lengths(fasta_paths[arm]),
                        operating_bitscore=args.operating_bitscore)
                else:
                    e["surviving_call_shape"] = {
                        "state": "skipped: no --arm-fasta for this arm, so contig lengths "
                                 "are unknown and the uncontrolled figure would be reported "
                                 "without the length control that decides it"}
                arms[arm][key] = e

    panel = {}
    if args.panel_rows and args.panel_viral_hits and args.panel_cellular_hits:
        rows = list(csv.DictReader(args.panel_rows.open(), delimiter="\t"))
        pv = read_hsps(args.panel_viral_hits)
        pc = read_hsps(args.panel_cellular_hits)
        for overlap, margin in grid():
            key = f"overlap{overlap}_margin{margin:g}"
            panel[key] = {
                "in_index": ladder(rows, pv, pc, overlap=overlap, margin=margin,
                                   operating_bitscore=args.operating_bitscore),
                "is_production_point": (overlap, margin) == production_point(),
            }
            if args.panel_control_cellular_hits:
                # THE CONTROL ARM. Same rule, same panel, comparator swapped for the
                # uncontrolled Swiss-Prot. It must cost sensitivity: that is what shows the
                # contest can reject a genuine virus, so the controlled arm's zero cost is a
                # property of the comparator and not of a rule that never fires.
                pcc = read_hsps(args.panel_control_cellular_hits)
                panel[key]["uncontrolled_comparator"] = ladder(
                    rows, pv, pcc, overlap=overlap, margin=margin,
                    operating_bitscore=args.operating_bitscore)
            if args.heldout_viral_hits:
                hv = read_hsps(args.heldout_viral_hits)
                panel[key]["heldout_index"] = ladder(
                    rows, hv, pc, overlap=overlap, margin=margin,
                    operating_bitscore=args.operating_bitscore)

    manifest = {
        "script": "experiments/region_contest.py",
        **provenance.provenance(__file__),
        "seed": args.seed,
        "operating_bitscore": args.operating_bitscore,
        "significance": SIGNIFICANCE,
        "viral_index": args.viral_index,
        "cellular_index": args.cellular_index,
        "control_cellular_index": (args.control_cellular_index
                                   if (args.control_cellular_hits
                                       or args.panel_control_cellular_hits) else None),
        "what_the_control_arm_is_for": _control_arm_sentence(
            args.control_cellular_index
            if (args.control_cellular_hits or args.panel_control_cellular_hits) else None),
        "rule": rule(),
        # The rule's own content hash, so "pre-declared" is checkable rather than asserted:
        # a grid edited between the declaration and the run changes this.
        "rule_sha256": provenance._sha(RULE),
        "arms": arms,
        "panel": panel,
        "what_this_does_not_establish": [
            "That a removed call was wrong. A bacterial contig carrying a prophage genuinely "
            "contains viral protein, and the cellular comparator is a NAME test that leaves "
            "prophage genes annotated as bacterial in the index - so the rule refuses some "
            "genuine prophage-borne calls. Separating those needs a per-gene census against "
            "an index of prophage regions, which does not exist here.",
            "That the surviving calls are novel. A call is an identification of the nearest "
            "named relative; SPEC 11.1 and 11.19 stand unchanged.",
            "That Kraken2 placing a contig outside Viruses makes it non-viral. At confidence "
            "0.1 it is conservative on contigs, so the background arms are an upper bound on "
            "the false-call rate in one direction and the prophage argument bounds it in the "
            "other.",
        ],
    }
    out = args.out / f"region_contest_s{args.seed}.json"
    out.write_text(json.dumps(manifest, indent=2, sort_keys=True) + "\n")
    print(json.dumps({"wrote": str(out),
                      "arms": {a: {k: {"rate_before": e["rate_before"],
                                       "rate_after": e["rate_after"]}
                                   for k, e in d.items() if e["is_production_point"]}
                               for a, d in arms.items()}}, indent=2))


if __name__ == "__main__":
    main()
