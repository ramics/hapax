#!/usr/bin/env python3
"""Compare the tools at MATCHED false-call rate on real background, not at their defaults.

WHY THIS EXISTS, AND IT IS A CORRECTION TO THIS REPO'S OWN BENCHMARK.
`results/opensource_bench/` compared five runs at each tool's own operating point and
controlled every one of them with a dinucleotide shuffle and nothing else. Two things follow
that the report could not say:

  1. A shuffled null is not a bias statement. It says what a tool reads on sequence carrying
     no information. It does not say what a tool reads on REAL sequence for the wrong reason,
     and only the second can be removed by a control. Every tool there read 0-1.58% on the
     shuffle and none was measured on real non-viral sequence at all.
  2. Comparing call rates at each tool's default compares operating points. That report's own
     headline finding is that the operating point dominates the tool - one Jaeger flag moves
     its coverage 27-fold - so a table of defaults cannot rank the tools, and saying one is
     "better on the ladder" while it calls 16x more of the library is not a comparison.

So this script measures every tool's false-call rate on the two real-background arms of
`viral_call_arms.py`, sweeps hapax's own operating point over a declared grid, and reads its
divergence-ladder retention at the point where its false-call rate MATCHES each competitor's.
That is the only reading of "beats" that survives the two points above.

THE GRID IS DECLARED HERE AND NOT CHOSEN AFTER LOOKING. It is the product of the bitscore
floors `classify_contigs.py` already sweeps (30/40/50/60/80/100) and a coverage ladder in
tenths. `--operating-bitscore 50` and no coverage floor is the production point and is always
reported beside whatever the match picks, so a reader can see what the match cost.

WHAT A MATCH DOES NOT ESTABLISH. The two background arms are upper bounds in opposite
directions and both are stated as such in `viral_call_arms.py`: rRNA is non-coding, which is
the easy case for a homology tool, and a contig Kraken2 placed outside Viruses is not
established as non-viral - prophage sequence is genuinely both, which SPEC 5.2 already
records as irreducible at ~50% identity over ~34 aa. A matched comparison on a bounded
control is a better comparison than an unmatched one on no control. It is not a truth.
"""
from __future__ import annotations

import argparse
import collections
import csv
import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))

import provenance
import search_hits
# The competitors' output parsers come from the script that already wrote the published
# census, imported rather than re-typed. Each of them RAISES where a copy would return an
# empty frame - "the search did not run" and "it found nothing" are different facts, and a
# second parser would be the third time this repo paid for the same duplication.
from opensource_bench_report import PARSERS, ToolOutputMissing

ROOT = Path(__file__).resolve().parents[1]

#: The operating-point grid. Bitscore floors are the ones `classify_contigs.py` already
#: sweeps; coverage floors are tenths. Declared before any result was read.
BITSCORES = (30.0, 40.0, 50.0, 60.0, 80.0, 100.0)
COVERAGES = (0.0, 0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9)
#: The production point, reported beside every match so the cost of matching is visible.
PRODUCTION = (50.0, 0.0)


def best_rows(hits: Path) -> dict[str, dict]:
    """Best-bitscore row per query, with the coverage the operating point reads."""
    best: dict[str, dict] = {}
    for row in search_hits.read_hits(hits, program="diamond_blastx"):
        q = row["qseqid"]
        qlen = row.get("qlen")
        cov = (abs(row["qend"] - row["qstart"]) + 1) / qlen if qlen else 0.0
        cand = {"bitscore": row["bitscore"], "pident": row["pident"],
                "query_coverage": round(cov, 4), "subject": row["sseqid"]}
        if q not in best or cand["bitscore"] > best[q]["bitscore"]:
            best[q] = cand
    return best


def called_at(best: dict[str, dict], bitscore: float, coverage: float) -> set[str]:
    return {q for q, r in best.items()
            if r["bitscore"] >= bitscore and r["query_coverage"] >= coverage}


PANEL_GENOMES = Path(__file__).resolve().parent / "panel_genomes.json"


class UnknownPanelGenome(KeyError):
    """Raised rather than falling back. Guessing a genome's nucleic-acid type from its name
    is how a declared fact becomes a default, which is the defect `library_facts.py` exists
    for."""


def genome_types() -> dict:
    d = json.loads(PANEL_GENOMES.read_text())
    return {acc: g["type"] for acc, g in d["genomes"].items()}


def genome_of(name: str) -> str:
    """The accession a ladder sequence came from. Names are `<acc>__r20__s3` or `<acc>___s1`
    (the shuffled rung), so the accession is everything before the first double underscore."""
    return name.split("__", 1)[0]


def ladder_retention(called: set[str], rows: list[dict], *,
                     types: dict | None = None) -> dict:
    """% of each rung called, and the shuffled rung, from the panel's own row table.

    SPLIT BY NUCLEIC-ACID TYPE, not only aggregated. The panel is 9 RNA genomes and 3 DNA
    (`experiments/panel_genomes.json`), and geNomad's markers and VirSorter2's default groups
    both lean dsDNA phage - so an aggregate percentage weights every tool by how well this
    particular panel matches its training, and reads low on a tool for a reason that is about
    the panel. The split is reported rather than corrected for: reweighting would invent a
    composition nobody measured. It raises on an undeclared accession.
    """
    types = genome_types() if types is None else types
    by_rate: dict[str, list[bool]] = collections.defaultdict(list)
    by_rate_type: dict[tuple[str, str], list[bool]] = collections.defaultdict(list)
    for row in rows:
        key = "shuffled" if row["arm"] == "shuffled" else f"r{int(float(row['rate'])*100):02d}"
        hit = row["name"] in called
        by_rate[key].append(hit)
        acc = genome_of(row["name"])
        if acc not in types:
            raise UnknownPanelGenome(
                f"{acc!r} is not declared in {PANEL_GENOMES.name}, so this rung cannot be "
                f"split by nucleic-acid type and an aggregate alone would hide which kind of "
                f"virus a tool lost. Add it with its GenBank LOCUS molecule. Declared: "
                f"{', '.join(sorted(types))}")
        by_rate_type[(key, types[acc])].append(hit)

    def cell(v):
        return {"sequences": len(v), "called": sum(v),
                "percent": round(100 * sum(v) / len(v), 1)}

    out = {k: cell(v) for k, v in sorted(by_rate.items())}
    for (k, t), v in sorted(by_rate_type.items()):
        out[k][f"percent_{t}"] = cell(v)["percent"]
        out[k][f"sequences_{t}"] = len(v)
    return out


def realised_identity(hits: Path, rows: list[dict]) -> dict:
    """The amino-acid identity each rung ACHIEVED against the unmutated panel proteins.

    WHY A RUNG NEEDS THIS. The ladder's rungs are uniform random NUCLEOTIDE substitution
    rates, and `results/opensource_bench/` already states the consequence: 40% substitution
    is nearer than hapax's real operating point of a median 47.8% amino-acid identity to
    anything published, so a curve indexed by substitution rate cannot be read against the
    real problem. Random substitution ignores the genetic code, so it costs amino-acid
    identity faster than real divergence does at the same nucleotide distance, and the
    conversion is not a constant - it differs per gene. Measured per rung, the curve can be
    read on the axis that matters.

    It is measured against the panel genomes' OWN CDS translations, so it is the identity
    to the unmutated original and not to whatever relative a database offered.
    """
    best: dict[str, float] = {}
    weight: dict[str, float] = {}
    for row in search_hits.read_hits(hits, program="diamond_blastx"):
        q, aln = row["qseqid"], row["length"]
        # Length-weighted mean identity over the best HSP per query-subject pair, so one
        # short high-identity gene does not stand for a whole genome. A bare maximum reads
        # the most conserved gene and calls it the genome's distance, which is the defect
        # SPEC 2.2 records: one contig's own genes differ by a median 17.4 points.
        best[q] = best.get(q, 0.0) + row["pident"] * aln
        weight[q] = weight.get(q, 0.0) + aln
    per_rate: dict[str, list[float]] = collections.defaultdict(list)
    for row in rows:
        if row["arm"] == "shuffled":
            key = "shuffled"
        else:
            key = f"r{int(float(row['rate'])*100):02d}"
        name = row["name"]
        if name in weight and weight[name]:
            per_rate[key].append(best[name] / weight[name])
    out = {}
    for key, vals in sorted(per_rate.items()):
        vals = sorted(vals)
        out[key] = {"sequences_with_any_hit": len(vals),
                    "median_aa_identity_percent": round(vals[len(vals) // 2], 1),
                    "min": round(vals[0], 1), "max": round(vals[-1], 1)}
    for key in sorted({("shuffled" if r["arm"] == "shuffled"
                        else f"r{int(float(r['rate'])*100):02d}") for r in rows}):
        out.setdefault(key, {"sequences_with_any_hit": 0,
                             "median_aa_identity_percent": None,
                             "note": "no rung sequence produced any hit against the "
                                     "panel's own proteins, so this rung has no realised "
                                     "identity. That is a census, not a zero"})
    return out


def read_members(path: Path) -> list[str]:
    return [l.strip() for l in path.open() if l.strip()]


def read_calls(tool: str, path: Path) -> tuple[set[str], set[str] | str | None]:
    """A competitor's calls and what it was willing to score, through the shared parser."""
    if tool not in PARSERS:
        raise SystemExit(f"no parser for {tool!r}; known: {sorted(PARSERS)}")
    head, _, label = str(path).partition("#")
    try:
        parsed = (PARSERS[tool](Path(head), label) if label
                  else PARSERS[tool](Path(head)))
    except ToolOutputMissing as exc:
        raise SystemExit(str(exc))
    return parsed["calls"], parsed["scored"]


def competitor_entry(*, asked: int, called: int, scored: int | None) -> dict:
    """One tool's census on one arm, with BOTH denominators.

    THE DENOMINATOR IS WHAT THE TOOL WAS ASKED, never the rows it wrote - the hit-only
    denominator defect `results/known_positive/` exists to correct. But the refusal count has
    to sit beside it rather than behind it, because a tool that declines to look at most of
    what it is handed looks specific for free: Jaeger at its defaults scores 126 of the 7,046
    Kraken2-background contigs, so its rate over its own rows and its rate over what it was
    asked differ by a factor of forty, and VirSorter2 declines about half of what it is given.

    `scored=None` means the tool answered for everything, which is recorded as the string
    "all" rather than as a count equal to `asked`: "it looked at everything" and "it looked at
    exactly as many as it was asked" are different claims and only the first is a property of
    the tool.
    """
    return {
        "asked": asked, "called": called,
        "rate": round(called / asked, 6),
        "scored": "all" if scored is None else scored,
        "rate_over_scored": (round(called / scored, 6)
                             if scored not in (None, 0) else None),
    }


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--out", type=Path, required=True)
    ap.add_argument("--members", type=Path, required=True)
    ap.add_argument("--panel-rows", type=Path, required=True,
                    help="panel_rows.tsv from opensource_bench.py")
    ap.add_argument("--hapax-hits", action="append", default=[], metavar="ARM=PATH",
                    help="the viral index's DIAMOND output for one arm; repeatable")
    ap.add_argument("--panel-identity-hits", type=Path, default=None,
                    help="DIAMOND output of the ladder against the panel's own CDS "
                         "translations, for the realised-identity axis")
    ap.add_argument("--tool", action="append", default=[], metavar="TOOL:ARM=DIR",
                    help="a competitor's OUTPUT DIRECTORY for one arm, read through the "
                         "published census script's own parser; repeatable. Spell the key "
                         "`TOOL:ARM`, or `LABEL|TOOL:ARM` to give two runs of one tool "
                         "their own columns. A protein_tier directory takes a `#label` "
                         "suffix naming which arm inside it")
    ap.add_argument("--seed", type=int, default=1)
    args = ap.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)

    hapax_hits = {}
    for spec in args.hapax_hits:
        arm, path = spec.split("=", 1)
        hapax_hits[arm] = best_rows(Path(path))
    panel_rows = list(csv.DictReader(args.panel_rows.open(), delimiter="\t"))

    tools: dict[str, dict[str, tuple]] = collections.defaultdict(dict)
    for spec in args.tool:
        key, path = spec.split("=", 1)
        label, arm = key.split(":", 1)
        # `LABEL|TOOL` lets two arms of the same tool be separate columns - the protein
        # tier against the full viral index and against the held-out one are the same
        # parser and different runs. Without the bar, the label IS the tool.
        label, _, tool = label.partition("|")
        tools[label][arm] = read_calls(tool or label, Path(path))

    members = {p.stem[len("members_"):]: read_members(p)
               for p in sorted(args.members.glob("members_*.txt"))}

    # ---- hapax's own sweep -------------------------------------------------------------
    sweep = []
    for bits in BITSCORES:
        for cov in COVERAGES:
            point = {"bitscore": bits, "coverage": cov,
                     "is_production_point": (bits, cov) == PRODUCTION}
            for arm, best in hapax_hits.items():
                called = called_at(best, bits, cov)
                if arm == "panel":
                    point["ladder"] = ladder_retention(called, panel_rows)
                else:
                    asked = len(members.get(arm, [])) or len(best)
                    point[arm] = {"asked": asked, "called": len(called),
                                  "rate": round(len(called) / asked, 6) if asked else None}
            sweep.append(point)

    # ---- the competitors, on the same arms ---------------------------------------------
    competitors = {}
    for tool, arms in tools.items():
        entry = {}
        for arm, (calls, scored) in arms.items():
            if arm == "panel":
                entry["ladder"] = ladder_retention(calls, panel_rows)
                entry["ladder_scored"] = (len(scored) if isinstance(scored, set)
                                          else scored)
                continue
            asked = len(members.get(arm, []))
            if not asked:
                raise SystemExit(f"arm {arm!r} has no members_{arm}.txt in {args.members}; "
                                 f"a call rate over a denominator nobody wrote is the "
                                 f"hit-only denominator defect results/known_positive/ "
                                 f"exists to correct")
            hit = calls & set(members[arm])
            # THE DENOMINATOR IS WHAT THE TOOL WAS ASKED, never the rows it wrote. The
            # refusal count sits beside it rather than behind it: VirSorter2 declines about
            # half of what it is handed, and a rate over what it answered reads twice as
            # good as a rate over what it was given.
            entry[arm] = competitor_entry(
                asked=asked, called=len(hit),
                scored=(len(scored & set(members[arm])) if isinstance(scored, set)
                        else None))
        competitors[tool] = entry

    # ---- the match ---------------------------------------------------------------------
    #
    # For each competitor and each background arm, the hapax operating point that is the
    # most sensitive one whose false-call rate on that arm is no worse than the
    # competitor's. "Most sensitive" is decided by r40 ladder retention, which is the
    # rung the published report's conclusions rest on; the whole sweep ships beside it so
    # another rung can be read instead.
    # A tool whose background arms are not the arms hapax was swept on cannot be matched at
    # all, and that has to be an explicit row rather than an absence: an empty table and a
    # comparison that never ran look identical. VirSorter2 is the case - it is two orders of
    # magnitude per contig slower than anything else here, so it was run on the >= 1,500 nt
    # length regime of each background arm, which is 269 of 7,046 contigs. Its specificity
    # is real and is reported in the census; it is simply not a rate over the same
    # denominator, and averaging the two would be the hit-only denominator defect again.
    matches = {}
    for tool, entry in competitors.items():
        for arm in sorted(a for a in entry if a.startswith("background")):
            if arm not in ("background_rrna", "background_taxonomic"):
                matches[f"{tool}|{arm}"] = {
                    "competitor_rate": entry[arm]["rate"],
                    "state": f"this tool was run on {arm!r}, which is not one of the arms "
                             f"hapax was swept on, so there is no shared denominator to "
                             f"match at. Its rate is in the census; the match is declined "
                             f"rather than taken over a different population.",
                    "competitor_asked": entry[arm]["asked"],
                    "competitor_scored": entry[arm]["scored"],
                }
                continue
            target = entry[arm]["rate"]
            eligible = [p for p in sweep
                        if p.get(arm, {}).get("rate") is not None
                        and p[arm]["rate"] <= target and "ladder" in p]
            if not eligible:
                matches[f"{tool}|{arm}"] = {
                    "competitor_rate": target,
                    "state": "no hapax operating point on the declared grid reaches this "
                             "false-call rate, so hapax cannot be read at this tool's "
                             "specificity and the comparison is refused rather than "
                             "approximated",
                }
                continue
            pick = max(eligible, key=lambda p: p["ladder"].get("r40", {}).get("percent", 0))
            matches[f"{tool}|{arm}"] = {
                "competitor_rate": target,
                "hapax_point": {"bitscore": pick["bitscore"], "coverage": pick["coverage"]},
                "hapax_rate_there": pick[arm]["rate"],
                "hapax_ladder_there": pick["ladder"],
                "competitor_ladder": entry.get("ladder"),
                "hapax_ladder_at_production_point": next(
                    (p["ladder"] for p in sweep if p["is_production_point"]), None),
            }

    manifest = {
        "what_this_is": "every tool's false-call rate on real non-viral sequence from the "
                        "same water, and hapax's divergence-ladder retention read at each "
                        "competitor's specificity rather than at its own default",
        "grid": {"bitscores": list(BITSCORES), "coverages": list(COVERAGES),
                 "production_point": {"bitscore": PRODUCTION[0],
                                      "coverage": PRODUCTION[1]},
                 "declared_before_any_result_was_read": True},
        "arms_asked": {k: len(v) for k, v in sorted(members.items())},
        "hapax_sweep": sweep,
        "competitors": competitors,
        "matched_specificity": matches,
        "realised_identity_per_rung": (realised_identity(args.panel_identity_hits,
                                                         panel_rows)
                                       if args.panel_identity_hits else
                                       {"state": "not measured - --panel-identity-hits "
                                                 "was not given, so every rung is "
                                                 "labelled by its substitution rate only "
                                                 "and cannot be read against the 47.8% "
                                                 "operating point"}),
        "what_a_match_does_not_establish": "both background arms are bounded controls and "
                                           "both bounds are stated in viral_call_arms.py. "
                                           "rRNA is non-coding, the easy case for a "
                                           "homology tool; a contig Kraken2 placed outside "
                                           "Viruses is not established as non-viral, and "
                                           "prophage sequence is genuinely both",
        "seed": args.seed,
        "provenance": provenance.provenance(__file__),
    }
    (args.out / f"matched_specificity_s{args.seed}.json").write_text(
        json.dumps(manifest, indent=2, sort_keys=True) + "\n")
    print(json.dumps({"competitors": competitors, "matched": matches}, indent=2)[:4000])


if __name__ == "__main__":
    main()
