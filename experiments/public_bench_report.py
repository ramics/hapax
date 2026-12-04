#!/usr/bin/env python3
"""The tables for results/public_bench/, starting with the leak census that decides
whether any other table in the file may be read.

ORDER MATTERS HERE AND IT IS THE POINT. Section 1 is not a result, it is the control:
per arm and per index date, the share of the arm whose best protein hit is a near-exact
match. That number says whether hapax's index contains the answer. An arm whose DECLARED
leak class says clean and whose measured census says leaky is **refused** - the table is
not written for it - unless `--record-measured-leak` is passed, which writes the correction
into the output instead of into the declaration. The declaration in
`experiments/public_benchmarks.json` was wrong on the first arm run and that is the normal
case, not the surprising one: `non-RefSeq` was a true statement in 2020 about a set that
has since been curated into RefSeq.

SECTION 2 IS THE AXIS. Each query genome is binned by the amino-acid identity of its best
hit against the LEAK-FREE index, not by a substitution rate. `results/bench_matched/` had
to convert its rungs into identities after the fact by searching each rung against the
panel's own proteins, and even then said plainly that *"uniform substitution is not
evolution, and it runs out"*: past 50% nothing aligned to its own proteins at all. Real
records deposited after a cutoff are divergent in the way viruses actually are, and the
bin is measured from the same search the call comes out of.

A BIN IS A PROPERTY OF THE GENOME, NOT OF THE FRAGMENT. The bin is computed once, from the
whole-genome arm against the leak-free index, and applied to every band. Binning each
fragment separately would let a tool's own length sensitivity move queries between bins -
a 500 nt window of a conserved gene reads closer than the genome it came from - and then
the per-bin call rate would be measuring the band and reporting it as distance.

THE DENOMINATOR IS STATED TWICE, ALWAYS. `asked` is what the tool was handed; `answered`
is what it scored. Three of the four tools decline part of every arm and the share they
decline is the largest single term in this comparison: `results/opensource_bench/`
published a Jaeger false-call rate over the rows Jaeger *wrote*, which was 1.8% of the arm.
Both rates are printed for every tool-arm pair, and a null `answered` stays null.
"""
from __future__ import annotations

import argparse
import collections
import json
import statistics
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))

import provenance
import public_benchmarks

#: A best hit at or above this identity, over at least this many aligned residues, is the
#: index holding the query's own protein rather than a homologue. 95% over 50 aa is
#: deliberately generous in the direction of calling a leak: the cost of missing one is a
#: sensitivity number that was the database talking, and the cost of over-calling one is a
#: footnote. Not tuned - declared here before the arms were read, and the measured
#: distribution is printed beside the threshold so a reader can move it.
LEAK_PIDENT = 95.0
LEAK_ALNLEN = 50

#: The identity bins. The boundaries are this project's own operating points, not round
#: numbers: 47.8% is hapax's measured median identity to anything published
#: (`cognate`'s measurement of these queries), 25% is where a profile starts to beat
#: pairwise search, and 20% is where 96.2% of hapax's real wastewater ORFs sit - below any
#: measured relative at all.
BINS = ((0.0, 20.0), (20.0, 25.0), (25.0, 35.0), (35.0, 47.8), (47.8, 70.0),
        (70.0, 95.0), (95.0, 100.01))
NO_HIT = "no hit"


def bin_label(lo: float, hi: float) -> str:
    """`95.0-100.01%` is the half-open bound, not a label anyone should read. The top bin
    is printed as its real range; the 100.01 exists only so that a pident of exactly 100
    lands somewhere, and a reader seeing it in a table would reasonably think the code was
    confused about what identity can be."""
    return f"{lo:g}-100%" if hi > 100 else f"{lo:g}-{hi:g}%"


def bin_of(pident: float | None) -> str:
    if pident is None:
        return NO_HIT
    for lo, hi in BINS:
        if lo <= pident < hi:
            return bin_label(lo, hi)
    return bin_label(*BINS[-1])


def published_summary(rows: list[dict]) -> list[dict]:
    """Pool the deposited benchmark table per (group, length, tool).

    The deposit holds one row per replicate, so the raw table is a sample and not a
    comparison - dumping all 120 of its RNA rows into a report puts the reader in front of
    the same condition a dozen times at a dozen values and leaves them to pool it. Pooled
    as n, median and observed min-max, which is the form the rest of this repo reports a
    repeated run in; a standard deviation over a handful of replicates estimates nothing.
    """
    by: dict[tuple[str, str, str], list[tuple[float, float]]] = collections.defaultdict(list)
    for r in rows:
        if r["Tool"] not in ("vs2", "dvf", "vf"):
            continue
        by[(r["Group"], r["Length"], r["Tool"])].append(
            (float(r["Recall"]), float(r["Precision"])))
    out = []
    for (group, length, tool), vals in sorted(by.items()):
        rec = sorted(v[0] for v in vals)
        prec = sorted(v[1] for v in vals)
        out.append({"group": group, "length": length, "tool": tool, "n": len(vals),
                    "recall_median": round(statistics.median(rec), 3),
                    "recall_min": round(rec[0], 3), "recall_max": round(rec[-1], 3),
                    "precision_median": round(statistics.median(prec), 3)})
    return out


def load_best_hits(d: Path, index: str, arm: str) -> dict:
    p = d / f"besthit_{index}_{arm}.json"
    if not p.exists():
        return {}
    return json.loads(p.read_text())


def leak_census(best: dict, asked: int) -> dict:
    """What share of an arm the index already holds, at the declared threshold."""
    near = [q for q, r in best.items()
            if r["pident"] >= LEAK_PIDENT and r["length"] >= LEAK_ALNLEN]
    pidents = sorted(r["pident"] for r in best.values())
    return {
        "asked": asked, "with_any_hit": len(best), "near_exact": len(near),
        "near_exact_share": round(len(near) / asked, 4) if asked else None,
        "pident_median": round(statistics.median(pidents), 1) if pidents else None,
        "pident_p90": round(pidents[int(0.9 * (len(pidents) - 1))], 1) if pidents else None,
        "threshold": {"pident": LEAK_PIDENT, "aligned_residues": LEAK_ALNLEN},
    }


NOT_A_SUPERSET = "n/a (calls not a subset)"


def rate(called: int, denom) -> str:
    """A fraction, or a statement of why there is not one. Never a number over 100%.

    `denom is None` is a tool that did not say how much it was willing to score;
    `denom == 0` is a tool that scored nothing, which is not a 0% recall but an empty
    denominator. And `called > denom` is neither: it means the numerator is not drawn from
    the denominator, which for VirSorter2 is the actual case - its calls come from
    `final-viral-score.tsv` while its scored census comes from `iter-0/all.pdg.gff.ftr`,
    and 535 of 934 genomes are called while 375 appear in the feature table. The rate over
    `asked` is the interpretable one there; this one is refused rather than printed as
    142.7%, which is a number a reader would have to reverse-engineer to distrust.
    `results/dna_arm/` recorded exactly that over-100% rate as a reporting defect.
    """
    if denom in (None, 0):
        return "—" if denom is None else "0/0"
    if called > denom:
        return NOT_A_SUPERSET
    return f"{100.0 * called / denom:.1f}%"


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--sets", type=Path, required=True)
    ap.add_argument("--labels", type=Path, required=True)
    ap.add_argument("--protein", type=Path, action="append", required=True,
                    help="public_bench_tools.py --out for a protein-tier run; repeatable, "
                         "one per index date. Repeatable rather than single because each "
                         "index date is run over the arms it can actually answer for: "
                         "re-searching 22 arms at three dates is 66 DIAMOND runs and most "
                         "of them answer no question.")
    ap.add_argument("--tools", type=Path, action="append", default=[],
                    help="public_bench_tools.py --out for a published-tool run; repeatable")
    ap.add_argument("--contest", type=Path, default=None,
                    help="public_bench_contest.py --out: the production rule's column. "
                         "Without it the report carries the protein tier only, which is "
                         "the route results/bench_matched/ reports and the route hapax has "
                         "already superseded; the table says which is which.")
    ap.add_argument("--published-table", type=Path, default=None,
                    help="VirSorter2's own deposited benchmark table, as the external "
                         "anchor on this harness")
    ap.add_argument("--out", type=Path, required=True)
    ap.add_argument("--seed", type=int, default=1)
    ap.add_argument("--leak-free-index", default="r222",
                    help="which index date the identity bins are computed against")
    ap.add_argument("--record-measured-leak", action="store_true",
                    help="write the correction into the output instead of refusing. "
                         "Without it, an arm whose declared leak class is clean and whose "
                         "measured census is leaky stops the report.")
    args = ap.parse_args()

    args.out.mkdir(parents=True, exist_ok=True)
    sets = json.loads(next(args.sets.glob("sets_s*.json")).read_text())
    labels = json.loads((args.labels / "query_labels.json").read_text())
    prot_runs = [json.loads(next(d.glob("tools_s*.json")).read_text())
                 for d in args.protein]
    # One merged view over the per-index protein runs. Keys carry the index label, so a
    # collision would mean two runs claiming the same (index, arm) pair; that is a
    # staging mistake and refusing is the only safe answer, because silently keeping one
    # would report whichever directory was listed last.
    prot = {"indexes": {}, "arms": {}, "results": {}}
    for d, run in zip(args.protein, prot_runs):
        for key, val in run["indexes"].items():
            prot["indexes"].setdefault(key, val)
        prot["arms"].update(run["arms"])
        for key, val in run["results"].items():
            if key in prot["results"]:
                raise SystemExit(f"{key} is reported by two protein directories; nothing "
                                 f"says which one the report should use")
            prot["results"][key] = val
            val["_dir"] = str(d)
    runs = [json.loads(next(d.glob("tools_s*.json")).read_text()) for d in args.tools]

    report: dict = {"seed": args.seed, "leak_free_index": args.leak_free_index,
                    "asymmetry": public_benchmarks.asymmetry(),
                    "bins": [bin_label(lo, hi) for lo, hi in BINS] + [NO_HIT],
                    "indexes": prot["indexes"], "leak": {}, "tables": {}}

    # ---- 1. the leak census, per arm per index --------------------------------------
    indexes = sorted(prot["indexes"])
    arms = sorted({r["arm"] for r in prot["results"].values()})
    refusals = []
    for arm in arms:
        if arm.endswith("_shuffled"):
            continue
        asked = prot["arms"][arm]["asked"]
        declared = sets["arms"].get(arm, {}).get("leak", [])
        row = {"declared_leak": declared, "per_index": {}}
        for idx in indexes:
            best = {}
            for d in args.protein:
                best.update(load_best_hits(d, idx, arm))
            if not best and not any(
                    r["arm"] == arm and r.get("index") == idx
                    for r in prot["results"].values()):
                continue  # this index was not run over this arm; absent, not clean
            row["per_index"][idx] = leak_census(best, asked)
        if "clean_for_hapax" in declared and row["per_index"]:
            worst = max((v["near_exact_share"] or 0.0)
                        for v in row["per_index"].values())
            if worst > 0.10:
                refusals.append((arm, round(worst, 4)))
        report["leak"][arm] = row
    if refusals and not args.record_measured_leak:
        raise SystemExit(
            "These arms declare `clean_for_hapax` and measure leaky; the report is not "
            "written until the declaration is corrected or --record-measured-leak is "
            "passed:\n" + "\n".join(f"  {a}: {s:.1%} near-exact at the worst index date"
                                    for a, s in refusals))
    report["leak_refusals_overridden"] = [
        {"arm": a, "worst_near_exact_share": s} for a, s in refusals]

    # ---- 2. the identity bins, from the leak-free index on whole genomes -------------
    whole = {}
    for d in args.protein:
        whole.update(load_best_hits(d, args.leak_free_index, "timesplit_whole"))
    if not whole:
        raise SystemExit(
            f"no besthit file for timesplit_whole at index {args.leak_free_index} in "
            f"{[str(d) for d in args.protein]}. The identity bins are the axis of this "
            f"whole report and there is no fallback: without them every per-bin table "
            f"would be computed over one bin and read as a distance curve.")
    query_bin, query_pident = {}, {}
    for acc in labels:
        r = whole.get(acc)
        query_bin[acc] = bin_of(r["pident"] if r else None)
        query_pident[acc] = r["pident"] if r else None
    report["tables"]["bin_census"] = {
        "computed_from": f"timesplit_whole against index {args.leak_free_index}",
        "why_whole_and_not_per_band": "a bin is a property of the genome; binning each "
                                      "fragment lets a tool's length sensitivity move "
                                      "queries between bins",
        "by_bin": dict(collections.Counter(query_bin.values())),
        "by_bin_and_class": {
            b: dict(collections.Counter(
                labels[a]["class"] for a in labels if query_bin[a] == b))
            for b in sorted(set(query_bin.values()))},
    }
    (args.out / "query_bins.json").write_text(json.dumps(
        {a: {"bin": query_bin[a], "pident": query_pident[a],
             "class": labels[a]["class"], "family": labels[a]["family"]}
         for a in sorted(labels)}, indent=0, sort_keys=True) + "\n")

    # ---- 3. every tool-arm result, both denominators ---------------------------------
    def fragment_owner(name: str) -> str:
        """`NC_012345|b1500|733` -> `NC_012345`. A fragment belongs to its genome."""
        return name.split("|")[0]

    # Keyed on (label, INDEX, arm). Without the index date, protein_tier at r222 and at
    # rFAM collide on the same arm and the later load silently wins - which it did: the
    # family-held-out arm's per-bin table was a copy of r222's, identical to the decimal
    # place, while the two rows' totals differed by 42 calls. The one place a collision
    # like this shows up is a per-bin table that disagrees with its own row total, so the
    # sums are checked below rather than trusted.
    calls_cache: dict[tuple[str, str, str], set[str]] = {}

    def load_calls(d: Path, stem: str) -> set[str] | None:
        p = d / f"calls_{stem}.txt"
        if not p.exists():
            return None
        return {fragment_owner(l.strip()) for l in p.open() if l.strip()}

    rows = []
    # A published-tool run also re-runs the protein tier, because an arm handed to
    # geNomad is handed to DIAMOND in the same invocation. Those rows are the same
    # measurement at the same index over the same arm as the protein directories', so
    # they are DROPPED here rather than merged: keeping both would double every
    # protein-tier row in the table, and reconciling them would be reconciling a run
    # with itself. The protein-tier column comes from --protein and nowhere else.
    for src, run, protein_dir in ([(d, r, True) for d, r in zip(args.protein, prot_runs)]
                                  + [(d, r, False) for d, r in zip(args.tools, runs)]):
        for key, res in sorted(run["results"].items()):
            arm, tool = res["arm"], res["tool"]
            if tool == "protein_tier" and not protein_dir:
                continue
            stem = (f"protein_tier_{res['index']}_{arm}" if tool == "protein_tier"
                    else f"{res.get('setting', tool)}_{arm}")
            rows.append({
                "tool": tool, "label": res.get("setting") or tool,
                "index": res.get("index") or run.get("index_for_published_tools"),
                "index_is_a_label_only": tool != "protein_tier",
                "arm": arm, "asked": res["asked"], "answered": res.get("answered"),
                "called": res["called"],
                "rate_of_asked": rate(res["called"], res["asked"]),
                "rate_of_answered": rate(res["called"], res.get("answered")),
                # How far outside the scored census the calls fall, so that a refused rate
                # carries its size rather than only its refusal.
                "calls_outside_answered": (
                    max(0, res["called"] - res["answered"])
                    if isinstance(res.get("answered"), int) else None),
                "seconds": res.get("seconds"),
                "note": res.get("answered_note"),
                "calls_dir": str(src), "calls_stem": stem})
            ck = (rows[-1]["label"], str(rows[-1]["index"]), arm)
            if ck in calls_cache:
                raise SystemExit(
                    f"two runs claim {ck}; one would silently replace the other's calls. "
                    f"Give them different --out directories or drop the duplicate.")
            calls_cache[ck] = load_calls(src, stem) or set()
    report["tables"]["tool_arm"] = rows

    # ---- 4. per-bin and per-class retention, on the arms that have a query identity --
    per_bin = {}
    for row in rows:
        arm = row["arm"]
        if not arm.startswith("timesplit") or arm.endswith("_shuffled"):
            continue
        calls = calls_cache.get((row["label"], str(row["index"]), arm), set())
        key = f"{row['label']}@{row['index']}/{arm}"
        buckets = collections.defaultdict(lambda: [0, 0])
        klass = collections.defaultdict(lambda: [0, 0])
        for acc in labels:
            b = query_bin[acc]
            buckets[b][1] += 1
            klass[labels[acc]["class"]][1] += 1
            if acc in calls:
                buckets[b][0] += 1
                klass[labels[acc]["class"]][0] += 1
        # The per-bin table counts only calls whose query carries a label and whose
        # fragments map back to a bin, so its total is at most the row's `called`. It
        # being LARGER, or a tool's two index dates reading identically while their
        # totals differ, is the signature of a calls file read for the wrong arm.
        binned = sum(c for c, _ in buckets.values())
        if binned > row["called"]:
            raise SystemExit(
                f"{key}: {binned} calls land in identity bins but the row records "
                f"{row['called']}. The calls file read here belongs to another arm or "
                f"another index date.")
        per_bin[key] = {
            "by_bin": {b: {"called": c, "of": n, "rate": rate(c, n)}
                       for b, (c, n) in sorted(buckets.items())},
            "by_class": {k: {"called": c, "of": n, "rate": rate(c, n)}
                         for k, (c, n) in sorted(klass.items())},
            "binned_total": binned, "row_called": row["called"],
            "calls_without_a_labelled_query": row["called"] - binned}
    report["tables"]["per_bin"] = per_bin

    # ---- 4b. the production rule, beside the route it replaced ----------------------
    if args.contest:
        c = json.loads(next(args.contest.glob("contest_s*.json")).read_text())
        report["tables"]["region_contest"] = {
            "what_this_is": "hapax as it now ships. The protein tier rows above are the "
                            "pre-rule route, kept because they are what "
                            "results/bench_matched/ reports and the only column a reader "
                            "can line up against it.",
            "rule": c["rule"], "production_point": c["production_point"],
            "comparator": c.get("comparator"),
            "by_arm": {arm: {k: v for k, v in res.items()
                             if k in ("asked", "called_before", "called_after",
                                      "rate_before", "rate_after", "removed")}
                       for arm, res in c["arms"].items()}}

    # ---- 5. the external anchor on this harness --------------------------------------
    if args.published_table:
        public_benchmarks.dataset("vs2_published_table")
        import csv
        with args.published_table.open() as fh:
            pub = [r for r in csv.DictReader(fh, delimiter="\t")
                   if "RNA" in r["Group"]]
        measured = {}
        for row in rows:
            if row["arm"].startswith("nonrefseq_RNA") and not row["arm"].endswith("_shuffled"):
                band = row["arm"].split("_b")[-1] if "_b" in row["arm"] else "whole"
                measured[f"{row['label']}/{band}"] = row["rate_of_asked"]
        report["tables"]["published_anchor"] = {
            "what_this_is": "VirSorter2's own deposited recall for the RNA groups, beside "
                            "what this harness measures on the same deposited sequences. A "
                            "large gap is a statement about this harness BEFORE it is a "
                            "statement about any tool.",
            "the_operating_points_are_not_the_same": "VirSorter2 runs here with all five "
                "groups included and --min-score 0.5, because an RNA-dominated query set "
                "handed its two-group default cannot be scored at all. Their published "
                "figure is their own paper's configuration, which this run does not "
                "reproduce and did not try to. So a gap in either direction is first a "
                "difference of operating point, and only after that a difference of "
                "harness - and never evidence about the tool, whose threshold dominates "
                "its database by an order of magnitude.",
            "limit": public_benchmarks.dataset(
                "vs2_nonrefseq")["one_more_limit_on_the_published_anchor"],
            "published": published_summary(pub),
            "how_published_rows_are_pooled":
                "The deposit carries one row per REPLICATE - up to a dozen per condition - "
                "so the raw table is not a comparison, it is a sample. Pooled per "
                "(group, length, tool) as n, median and observed min-max, the same way "
                "this repo reports a multi-seed run: an observed spread, never a "
                "standard deviation, because the sampling error of a handful of replicates "
                "swamps the dispersion it would be estimating.",
            "measured_here": measured}

    report["provenance"] = provenance.provenance(__file__)
    (args.out / f"report_s{args.seed}.json").write_text(
        json.dumps(report, indent=2, sort_keys=True) + "\n")
    write_tables(args.out / "TABLES.md", report)
    print(f"wrote {args.out}/report_s{args.seed}.json and TABLES.md")


def write_tables(path: Path, report: dict) -> None:
    """Every table in the report, generated. A number typed into prose has no provenance."""
    L = [f"# results/public_bench/ tables (seed {report['seed']})", "",
         "Generated by `experiments/public_bench_report.py`. Nothing here is typed.", "",
         "## 0. The asymmetry this whole directory is shaped by", "",
         report["asymmetry"], "",
         "## 1. Leak census — what the index already held, per arm per index date", "",
         "`near-exact` is a best hit at or above "
         f"{LEAK_PIDENT}% identity over at least {LEAK_ALNLEN} aligned residues: the index "
         "holding the query's own protein rather than a homologue. **Read this before any "
         "other table.**", ""]
    idxs = sorted(report["indexes"])
    L += ["| arm | asked | " + " | ".join(f"near-exact @{i}" for i in idxs)
          + " | " + " | ".join(f"median pident @{i}" for i in idxs) + " |",
          "|---|---:|" + "---:|" * (2 * len(idxs))]
    for arm, row in sorted(report["leak"].items()):
        if not row["per_index"]:
            continue
        first = next(iter(row["per_index"].values()))
        cells = []
        for i in idxs:
            v = row["per_index"].get(i, {})
            s = v.get("near_exact_share")
            cells.append("—" if s is None else f"{100 * s:.1f}%")
        for i in idxs:
            v = row["per_index"].get(i, {})
            cells.append("—" if v.get("pident_median") is None
                         else f"{v['pident_median']:.1f}")
        L.append(f"| `{arm}` | {first['asked']} | " + " | ".join(cells) + " |")
    if report.get("leak_refusals_overridden"):
        L += ["", "**Arms whose declared leak class was contradicted by the measurement:**",
              ""]
        for r in report["leak_refusals_overridden"]:
            L.append(f"- `{r['arm']}`: {r['worst_near_exact_share']:.1%} near-exact at the "
                     f"worst index date, against a declaration of `clean_for_hapax`.")

    bc = report["tables"]["bin_census"]
    L += ["", "## 2. The identity axis — where the query genomes actually sit", "",
          f"Computed from {bc['computed_from']}. {bc['why_whole_and_not_per_band']}.", "",
          "| bin | genomes | " + " | ".join(sorted(
              {k for v in bc["by_bin_and_class"].values() for k in v})) + " |",
          "|---|---:|" + "---:|" * len({k for v in bc["by_bin_and_class"].values()
                                        for k in v})]
    classes = sorted({k for v in bc["by_bin_and_class"].values() for k in v})
    for b, n in sorted(bc["by_bin"].items(), key=lambda kv: -kv[1]):
        per = bc["by_bin_and_class"].get(b, {})
        L.append(f"| {b} | {n} | " + " | ".join(str(per.get(c, 0)) for c in classes) + " |")

    L += ["", "## 3. Every tool on every arm, both denominators", "",
          "`of asked` is over what the tool was handed; `of answered` is over what it "
          "scored. They differ by the share the tool declines, which is the largest single "
          "term in this comparison.", "",
          "| tool | index | arm | asked | answered | called | of asked | of answered | s |",
          "|---|---|---|---:|---:|---:|---:|---:|---:|"]
    for r in sorted(report["tables"]["tool_arm"],
                    key=lambda r: (r["arm"], r["label"], str(r["index"]))):
        idx = (f"{r['index']}" if not r["index_is_a_label_only"]
               else f"{r['index']} (label)")
        ans = "null" if r["answered"] is None else r["answered"]
        L.append(f"| {r['label']} | {idx} | `{r['arm']}` | {r['asked']} | {ans} | "
                 f"{r['called']} | {r['rate_of_asked']} | {r['rate_of_answered']} | "
                 f"{r['seconds']} |")

    L += ["", "## 4. Retention by identity bin and by nucleic-acid class", "",
          "Bins and classes are per query GENOME, so a fragment counts for the genome it "
          "came from. Classes are ICTV's own genome-composition call, joined at family "
          "level; `unlabelled` is a query whose family NCBI taxonomy or the VMR could not "
          "resolve, and it is counted rather than dropped.", ""]
    for key, t in sorted(report["tables"]["per_bin"].items()):
        L += [f"### {key}", "",
              "| bin | called | of | rate |", "|---|---:|---:|---:|"]
        for b, v in t["by_bin"].items():
            L.append(f"| {b} | {v['called']} | {v['of']} | {v['rate']} |")
        L += ["", "| class | called | of | rate |", "|---|---:|---:|---:|"]
        for c, v in t["by_class"].items():
            L.append(f"| {c} | {v['called']} | {v['of']} | {v['rate']} |")
        L.append("")

    rc = report["tables"].get("region_contest")
    if rc:
        L += ["## 4b. The production rule, beside the route it replaced", "",
              rc["what_this_is"], "",
              f"Rule at its pre-declared production point "
              f"(overlap {rc['production_point']['overlap']}, margin "
              f"{rc['production_point']['margin_bits']} bits):", "",
              "| arm | asked | protein tier | after the rule | rate before | rate after |",
              "|---|---:|---:|---:|---:|---:|"]
        for arm, v in sorted(rc["by_arm"].items()):
            rb = "—" if v["rate_before"] is None else f"{100 * v['rate_before']:.1f}%"
            ra = "—" if v["rate_after"] is None else f"{100 * v['rate_after']:.1f}%"
            L.append(f"| `{arm}` | {v['asked']} | {v['called_before']} | "
                     f"{v['called_after']} | {rb} | {ra} |")
        L.append("")

    anchor = report["tables"].get("published_anchor")
    if anchor:
        L += ["## 5. The external anchor on this harness", "",
              anchor["what_this_is"], "", f"**Limit:** {anchor['limit']}", "",
              anchor["how_published_rows_are_pooled"], "",
              f"**Operating point:** {anchor['the_operating_points_are_not_the_same']}", "",
              "| group | length | tool | n | recall median | recall min-max | "
              "precision median |",
              "|---|---|---|---:|---:|---|---:|"]
        for r in anchor["published"]:
            L.append(f"| {r['group']} | {r['length']} | {r['tool']} | {r['n']} | "
                     f"{r['recall_median']} | {r['recall_min']}-{r['recall_max']} | "
                     f"{r['precision_median']} |")
        L += ["", "| this harness, same sequences | rate of asked |", "|---|---:|"]
        for k, v in sorted(anchor["measured_here"].items()):
            L.append(f"| {k} | {v} |")

    path.write_text("\n".join(L) + "\n")


if __name__ == "__main__":
    main()
