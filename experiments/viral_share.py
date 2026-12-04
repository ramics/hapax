#!/usr/bin/env python3
"""How much of a contig a VIRAL reference explains, against how much a CELLULAR one does.

WHY THIS FIELD EXISTS, AND IT IS AN ANSWER TO A MEASURED WEAKNESS RATHER THAN AN IDEA.
`results/viral_calls/` measures the cascade's viral route - a protein hit at the operating
point against an index declared viral - firing on **17.5% of the 7,046 contigs Kraken2
placed outside Viruses**, against Jaeger's 3.5% of the same contigs. That is the one arm of
that benchmark where hapax does not beat a published tool, and the reason is structural: a
bacterial contig carrying a **prophage** genuinely contains viral protein, so a
best-hit-anywhere rule calls the host contig. SPEC 5.2 already records that as irreducible
at the protein level - one protein can truthfully be both - but it is not irreducible at the
CONTIG level, and this is the quantity that separates the two cases:

  - a host contig with a prophage: a small stretch explained by viral records, most of the
    contig explained by cellular ones;
  - a viral contig: most of what is explained at all is explained by viral records.

So the field is the viral share of the explained sequence: the union of query intervals
covered by significant hits to a viral index, over that union plus the union covered by hits
to a cellular index. Unions, not best hits, because a divergent multi-gene genome's genes
each drift onto a different nearest relative - the mechanism `results/holdout_cascade/`
measured as a 36.6-point gap between per-subject and any-subject coverage.

THREE THINGS IT IS NOT.

**It is not a novelty score and carries no threshold.** It is reported as a continuum and
swept, exactly as coverage is, and `matched_specificity.py` reads it at each competitor's
own false-call rate rather than at a cut chosen here. A threshold picked to improve the
Kraken2 arm would be tuning against the benchmark.

**It is not a direction-free field.** Its bias is that a cellular index is far larger and
far better annotated than a viral one - Swiss-Prot's 576,073 reviewed sequences span all of
life against RefSeq viral's 722,823 records of one kind - so the denominator is served by
the richer index and the share leans LOW. That favours the specificity it is being used to
buy and penalises the sensitivity, so the direction is stated and the control below is what
removes it: the same field on the divergence ladder, whose sequences are known viral, says
what the share reads on material that genuinely is viral.

**It is not a replacement for the call.** A contig with no cellular hit at all has a share
of 1.0 and a contig with neither has no share, and those are different facts: the second is
recorded as absent rather than as 0 or 1. Jaccard(empty, empty) is 0 by the convention this
repo already fixed; a share of nothing over nothing is neither.
"""
from __future__ import annotations

import argparse
import csv
import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))

import provenance
import reference_classes
import search_hits

#: Significance floor for an HSP to contribute interval. A union is the one statistic a pile
#: of weak chance HSPs inflates without limit, because each one contributes interval - the
#: objection `results/holdout_cascade/` had to answer about the coverage gap - so the floor
#: is applied ONCE, here, to both sides. Written twice it would differ on the boundary: that
#: happened, on an HSP at exactly E = 1e-5, and cost a re-derivation.
SIGNIFICANCE = 1e-5


def union_length(spans: list[tuple[int, int]]) -> int:
    """Total query positions covered by a set of half-open-by-coordinate spans."""
    if not spans:
        return 0
    merged: list[list[int]] = []
    for lo, hi in sorted((min(a, b), max(a, b)) for a, b in spans):
        if merged and lo <= merged[-1][1] + 1:
            merged[-1][1] = max(merged[-1][1], hi)
        else:
            merged.append([lo, hi])
    return sum(hi - lo + 1 for lo, hi in merged)


def covered(hits: Path) -> tuple[dict[str, int], dict[str, int]]:
    """Union of covered query positions per contig, and each contig's length.

    From the alignment's own `qstart`/`qend`, never from `length`: `length` counts gap
    columns while `qlen` does not, which is how six leak contigs came to carry a query
    coverage above 1.0 in a committed table. A fraction of a contig cannot exceed the
    contig.
    """
    spans: dict[str, list[tuple[int, int]]] = {}
    qlen: dict[str, int] = {}
    for row in search_hits.read_hits(hits, program="diamond_blastx"):
        if row["evalue"] >= SIGNIFICANCE:
            continue
        q = row["qseqid"]
        spans.setdefault(q, []).append((row["qstart"], row["qend"]))
        qlen[q] = row["qlen"]
    return {q: union_length(v) for q, v in spans.items()}, qlen


def shares(viral_hits: Path, cellular_hits: Path) -> dict[str, dict]:
    v_cov, v_len = covered(viral_hits)
    c_cov, c_len = covered(cellular_hits)
    lens = {**c_len, **v_len}
    out = {}
    for contig in set(v_cov) | set(c_cov):
        v, c = v_cov.get(contig, 0), c_cov.get(contig, 0)
        total = v + c
        out[contig] = {
            "viral_nt": v, "cellular_nt": c, "contig_nt": lens.get(contig),
            # Not a union of the two sides: a position explained by both counts on both,
            # and the share is "of the explaining that happened, how much was viral". A
            # merged union would make a position hit by both indexes vanish from the
            # numerator and the denominator alike.
            "viral_share": round(v / total, 4) if total else None,
            "viral_frac_of_contig": (round(v / lens[contig], 4)
                                     if lens.get(contig) else None),
        }
    return out


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--out", type=Path, required=True)
    ap.add_argument("--arm", action="append", default=[], required=True,
                    metavar="ARM=VIRAL_TSV,CELLULAR_TSV",
                    help="one arm's two DIAMOND outputs, each over the SAME queries with "
                         "--max-target-seqs above 1; repeatable")
    ap.add_argument("--viral-index", default="viral",
                    help="the index name whose class is checked against "
                         "reference_classes.json")
    ap.add_argument("--cellular-index", default="sprot")
    ap.add_argument("--seed", type=int, default=1)
    args = ap.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)

    # The two sides are checked against the declarations rather than trusted from the flag
    # names, so "--viral-index sprot" is a refusal and not a silently inverted field.
    if not reference_classes.is_viral_reference(args.viral_index):
        raise SystemExit(f"{args.viral_index!r} is declared "
                         f"{reference_classes.reference_class(args.viral_index)!r}, not a "
                         f"viral class, so it cannot be this field's numerator")
    if reference_classes.is_viral_reference(args.cellular_index):
        raise SystemExit(f"{args.cellular_index!r} is a viral class, so the share would be "
                         f"viral over viral and read 1.0 everywhere")

    manifest = {"significance_evalue": SIGNIFICANCE,
                "viral_index": args.viral_index,
                "viral_index_class": reference_classes.reference_class(args.viral_index),
                "cellular_index": args.cellular_index,
                "cellular_index_class":
                    reference_classes.reference_class(args.cellular_index),
                "the_bias_and_its_direction":
                    "a cellular index is larger and better annotated than a viral one, so "
                    "the denominator is served by the richer index and the share leans "
                    "LOW. That favours specificity and penalises sensitivity, which is the "
                    "direction this field is being used in, so the ladder arm below is the "
                    "control that says what it reads on sequence that IS viral",
                "arms": {}}
    for spec in args.arm:
        arm, paths = spec.split("=", 1)
        viral_tsv, cellular_tsv = paths.split(",", 1)
        per_contig = shares(Path(viral_tsv), Path(cellular_tsv))
        with open(args.out / f"viral_share_{arm}_s{args.seed}.tsv", "w", newline="") as fh:
            cols = ["contig", "contig_nt", "viral_nt", "cellular_nt", "viral_share",
                    "viral_frac_of_contig"]
            w = csv.DictWriter(fh, fieldnames=cols, delimiter="\t")
            w.writeheader()
            for contig in sorted(per_contig):
                w.writerow({"contig": contig,
                            **{k: ("" if v is None else v)
                               for k, v in per_contig[contig].items()}})
        vals = sorted(r["viral_share"] for r in per_contig.values()
                      if r["viral_share"] is not None)
        manifest["arms"][arm] = {
            "contigs_with_any_significant_hit": len(per_contig),
            "contigs_with_a_share": len(vals),
            "contigs_without_a_share": len(per_contig) - len(vals),
            "what_without_a_share_means": "no significant hit to either index, so the "
                                          "share is neither 0 nor 1 and is recorded as "
                                          "absent",
            "share_quartiles": ([vals[len(vals) // 4], vals[len(vals) // 2],
                                 vals[3 * len(vals) // 4]] if vals else None),
            "share_above_0.9": sum(1 for v in vals if v > 0.9),
            "share_below_0.1": sum(1 for v in vals if v < 0.1),
            "viral_only_no_cellular_hit": sum(1 for v in vals if v == 1.0),
        }
        print(f"{arm}: {json.dumps(manifest['arms'][arm])}", flush=True)
    manifest["seed"] = args.seed
    manifest["reference_class_provenance"] = reference_classes.provenance_fields()
    manifest["provenance"] = provenance.provenance(__file__)
    (args.out / f"viral_share_s{args.seed}.json").write_text(
        json.dumps(manifest, indent=2, sort_keys=True) + "\n")


if __name__ == "__main__":
    main()
