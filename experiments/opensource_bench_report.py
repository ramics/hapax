"""Read the benchmarked tools' own outputs into one call table, and print the tables.

WHY A SECOND SCRIPT. `opensource_bench.py` builds the arms and is the only thing that
writes sequence; this reads what the tools wrote and is the only thing that counts. The
split exists so a tool can be re-run without rebuilding an arm, and so that every
denominator in the report comes from the arm census rather than from the tool's output -
the defect `results/known_positive/` was built to correct, where a call table assembled by
grouping a score frame left every silent query out of its own denominator.

EVERY PARSER RAISES RATHER THAN RETURNING EMPTY. A tool that produced no table and a tool
that called nothing look identical in a count, and one of them is a run that never
happened. So each parser requires its file to exist and records the number of rows it
read; "no calls" is written as an explicit census with the number of contigs asked beside
it.

WHAT COUNTS AS A CALL, per tool, at its own default operating point:

  jaeger       `prediction == "phage"` in `*_jaeger.tsv`. Jaeger scores no contig shorter
               than `--fsize` (default 2,000), and `--min-len` below `--fsize` is silently
               raised back to it in legacy mode - it logs the override and runs anyway, so
               a caller who passes only `--min-len` gets the default floor and a table that
               looks like a complete answer. The relaxed arm here passes both.
  genomad      `virus_score >= 0.7` plus the post-classification filters of the default
               preset, which is what lands a sequence in `*_virus_summary.tsv`. The
               aggregated score table is read as well, so the refusal census separates
               "scored and not called" from "never scored".
  virsorter2   `final-viral-score.tsv`, which holds only sequences above `--min-score`
               (default 0.5). Its default `--include-groups` is `dsDNAphage,ssDNA`: on a
               wastewater library the RNA viruses are the point, so the headline run passes
               every group the database carries and the default-group run is reported
               beside it as the handicap it is.
"""
from __future__ import annotations

import argparse
import csv
import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))

import provenance
from opensource_bench import BANDS, band_of, read_fasta


class ToolOutputMissing(RuntimeError):
    """Raised instead of reporting zero calls for a run that did not happen."""


def _tsv(path: Path) -> list[dict]:
    if not path.exists():
        raise ToolOutputMissing(f"{path} does not exist: the run did not produce it")
    with path.open() as fh:
        rows = list(csv.DictReader(fh, delimiter="\t"))
    return rows


def parse_jaeger(outdir: Path) -> dict:
    """Jaeger writes <input stem>_jaeger.tsv under a directory named for the model."""
    hits = [p for p in outdir.rglob("*_jaeger.tsv") if "_phages_" not in p.name]
    if len(hits) != 1:
        raise ToolOutputMissing(f"expected one jaeger table under {outdir}, found {hits}")
    rows = _tsv(hits[0])
    scored = {r["contig_id"]: r for r in rows}
    calls = {k for k, r in scored.items() if r["prediction"] == "phage"}
    return {"tool": "jaeger", "table": str(hits[0]), "scored": set(scored),
            "calls": calls, "rows": len(rows),
            "score": {k: float(r["phage_score"]) for k, r in scored.items()}}


def parse_genomad(outdir: Path) -> dict:
    """geNomad's calls, from the virus summary, and its census, from the aggregated table.

    THE `_provirus_` EXCLUSION IS LOAD-BEARING. `find-proviruses` writes a SECOND
    aggregated table, `*_provirus_aggregated_classification.tsv`, one row per excised
    provirus region rather than per input sequence - so on any arm where geNomad excises a
    provirus there are two tables, and this function's "expected one" check fires. That
    never happened on `results/bench_matched/`'s panel because 9 of its 12 genomes are RNA
    and the three DNA ones yielded none; it fires immediately on a panel with tailed
    phage in it. The region table is not a census of what geNomad was ASKED, and counting
    its rows as `scored` would inflate the denominator with regions instead of sequences,
    so it is excluded by name and the check is kept rather than loosened.

    Found independently by two threads on the same day, from two directions: a
    whole-genome time-split arm and a tailed-phage panel. Nothing previously
    recorded changes either way, because a directory carrying both tables could
    not be parsed at all before.
    """
    agg = [p for p in outdir.rglob("*_aggregated_classification.tsv")
           if "_provirus_" not in p.name]
    summ = [p for p in outdir.rglob("*_virus_summary.tsv")]
    if len(agg) != 1:
        raise ToolOutputMissing(f"expected one aggregated table under {outdir}: {agg}")
    if len(summ) != 1:
        raise ToolOutputMissing(f"expected one virus summary under {outdir}: {summ}")
    scored = {r["seq_name"]: r for r in _tsv(agg[0])}
    # Provirus rows carry coordinates appended to the name; the call belongs to the contig.
    calls = {r["seq_name"].split("|")[0] for r in _tsv(summ[0])}
    return {"tool": "genomad", "table": str(summ[0]), "scored": set(scored),
            "calls": calls, "rows": len(scored),
            "score": {k: float(r["virus_score"]) for k, r in scored.items()}}


def parse_virsorter2(workdir: Path) -> dict:
    """Calls from `final-viral-score.tsv`; the refusal census from the feature table.

    `final-viral-score.tsv` holds only what cleared `--min-score`, so on its own it cannot
    say how much of the arm VirSorter2 was willing to score. The intermediate
    `iter-0/all.pdg.gff.ftr` can: it is one row per sequence that got through gene calling
    and featurisation, and on this assembly that is about half of what was handed in - the
    rest produced too little gene structure to featurise, which is a refusal and not a
    negative. Where that file is absent the count stays unknown rather than being filled
    in from the calls.
    """
    score = workdir / "final-viral-score.tsv"
    rows = _tsv(score)
    # VirSorter2 renames sequences with ||full, ||partial or ||rbs:... suffixes.
    def base(name: str) -> str:
        return name.split("||")[0]

    ftr = workdir / "iter-0/all.pdg.gff.ftr"
    featurised = {base(r["seqname"]) for r in _tsv(ftr)} if ftr.exists() else None
    calls = {base(r["seqname"]) for r in rows}
    # THE FEATURE TABLE IS NOT A SUPERSET OF THE CALLS, which is why `scored` is a union
    # and not the feature table alone. VirSorter2 admits a sequence with fewer than two
    # genes if it carries a hallmark (`iter-0/viral-lt2gene-w-hallmark.fa`), and that
    # channel does not pass through featurisation - so `final-viral-score.tsv` holds
    # sequences `all.pdg.gff.ftr` does not. Measured on the DNA arm's 2,000-contig
    # background: 2 of 6 calls at the default and 4 of 141 at `--min-score 0` are absent
    # from the feature table, which made the "of what it scored" rate read 141/137 - over
    # 100%, and a rate over 100% is the only reason this was found. A called sequence was
    # evidently scored by SOME route, so the denominator is the union; the sequences that
    # reached it without being featurised are reported as their own census rather than
    # folded in silently, because they are a different kind of evidence.
    scored = None if featurised is None else featurised | calls
    out = {"tool": "virsorter2", "table": str(score), "scored": scored, "calls": calls,
           "rows": len(rows),
           "score": {base(r["seqname"]): float(r["max_score"]) for r in rows}}
    if featurised is not None:
        out["featurised"] = len(featurised)
        out["called_without_being_featurised"] = sorted(calls - featurised)
    return out


#: `scored` for a tool that imposes no length floor at all. DIAMOND blastx searches every
#: sequence it is handed, so "how many did it score" is "all of them" - which is a
#: different statement from VirSorter2's `None`, where the output simply does not say, and
#: the two must not collapse into one value.
SCORED_EVERYTHING = "all"


def parse_protein_tier(outdir: Path, label: str = "all") -> dict:
    """The cascade's protein route, from `opensource_bench_protein_tier.py`'s call list."""
    calls = outdir / f"calls_{label}.txt"
    manifest = sorted(outdir.glob("protein_tier_s*.json"))
    if not calls.exists() or not manifest:
        raise ToolOutputMissing(
            f"{calls} or a protein_tier manifest is missing under {outdir}: the search did "
            f"not run. An empty call list and a search that never ran are not the same.")
    return {"tool": "protein_tier", "table": str(calls),
            "scored": SCORED_EVERYTHING,
            "calls": {l.strip() for l in calls.open() if l.strip()},
            "rows": sum(1 for _ in calls.open()), "score": {}}


PARSERS = {"jaeger": parse_jaeger, "genomad": parse_genomad,
           "virsorter2": parse_virsorter2, "protein_tier": parse_protein_tier}


def _parse(tool: str, path: str) -> dict:
    """`PATH` or `PATH#NAME`, where the name picks one output inside a directory.

    The protein tier writes one call list per arm into a single directory rather than one
    directory per arm, so its spec needs to say which. Nothing else does, and a spec with
    no `#` behaves as it did.
    """
    if "#" in path:
        head, name = path.split("#", 1)
        return PARSERS[tool](Path(head), name)
    return PARSERS[tool](Path(path))


def arm_members(work: Path) -> dict[str, list[str]]:
    out = {}
    for path in sorted(work.glob("members_*.txt")):
        out[path.stem[len("members_"):]] = [l.strip() for l in path.open() if l.strip()]
    if "all" not in out:
        raise ToolOutputMissing(f"no arm membership files in {work}")
    return out


def census(result: dict, arms: dict[str, list[str]], lengths: dict[str, int]) -> dict:
    """Calls over contigs ASKED, per arm and per length band, plus the refusal census."""
    everything = result["scored"] == SCORED_EVERYTHING
    out = {}
    for arm, members in arms.items():
        asked = len(members)
        called = sum(1 for m in members if m in result["calls"])
        if everything:
            scored = asked
        elif result["scored"] is None:
            scored = None
        else:
            scored = sum(1 for m in members if m in result["scored"])
        bands = {}
        for lo, hi in BANDS:
            key = f"{lo}-{hi}" if hi < 10**9 else f"{lo}+"
            in_band = [m for m in members if lo <= lengths[m] < hi]
            if everything:
                band_scored = len(in_band)
            elif result["scored"] is None:
                band_scored = None
            else:
                band_scored = sum(1 for m in in_band if m in result["scored"])
            bands[key] = {
                "asked": len(in_band),
                "called": sum(1 for m in in_band if m in result["calls"]),
                "scored": band_scored,
            }
        out[arm] = {"asked": asked, "called": called, "scored": scored,
                    "called_frac": called / asked if asked else None,
                    "unscored": None if scored is None else asked - scored,
                    "bands": bands}
    return out


def panel_census(result: dict, work: Path) -> dict:
    """Detection against TRUE divergence, which is the only axis a database cannot see.

    Reported per rung over the sequences asked, with the shuffled rung of the same genomes
    as that tool's own floor. Rate 0 is the control: a tool that misses published genomes
    there is misconfigured and the rungs below it say nothing.
    """
    rows = _tsv(work / "panel_rows.tsv")
    everything = result["scored"] == SCORED_EVERYTHING
    out: dict[str, dict] = {}
    for row in rows:
        key = "shuffled" if row["arm"] == "shuffled" else f"r{int(float(row['rate'])*100):02d}"
        cell = out.setdefault(key, {"asked": 0, "called": 0, "scored": 0,
                                    "by_accession": {}})
        cell["asked"] += 1
        called = row["name"] in result["calls"]
        cell["called"] += int(called)
        if everything or (result["scored"] is not None
                          and row["name"] in result["scored"]):
            cell["scored"] += 1
        acc = cell["by_accession"].setdefault(row["accession"], {"asked": 0, "called": 0})
        acc["asked"] += 1
        acc["called"] += int(called)
    for cell in out.values():
        cell["called_frac"] = cell["called"] / cell["asked"] if cell["asked"] else None
    return out


def agreement(report: dict, arms: dict[str, list[str]], arm: str) -> list[dict]:
    """Do two tools call the SAME contigs, against what independence would give?

    AN OVERLAP COUNT ON ITS OWN SAYS NOTHING. Two tools that each call 6% of an arm share
    contigs by arithmetic, and the share rises with either one's rate, so a raw
    intersection reads as agreement for a reason that is not agreement. The control is the
    count independence predicts at the two measured rates - |A||B|/N - and the ratio to it
    is the only readable number here. A ratio near 1 is two instruments finding unrelated
    things; well above 1 is two instruments finding the same things.

    Only runs that searched this arm are paired. A tool that was never handed the arm would
    otherwise contribute an intersection of zero and read as maximal disagreement.
    """
    members = set(arms[arm])
    runs = {label: set(block["call_ids"]) & members
            for label, block in report["real"].items() if arm in block["census"]}
    rows = []
    for i, a in enumerate(sorted(runs)):
        for b in sorted(runs)[i + 1:]:
            both, n = len(runs[a] & runs[b]), len(members)
            expected = len(runs[a]) * len(runs[b]) / n if n else 0.0
            union = len(runs[a] | runs[b])
            rows.append({"a": a, "b": b, "a_calls": len(runs[a]), "b_calls": len(runs[b]),
                         "both": both, "expected_if_independent": round(expected, 2),
                         "ratio": round(both / expected, 2) if expected else None,
                         "jaccard": round(both / union, 4) if union else None})
    return rows


def write_tables(path: Path, report: dict) -> None:
    """Every table in the report, generated from this run's own census.

    Generated rather than typed, because this repo has had to withdraw claims whose prose
    drifted from its outputs, and a benchmark table is prose about somebody else's tool.
    """
    out = ["# Tables, generated by `experiments/opensource_bench_report.py`",
           "",
           "## Calls over contigs asked",
           "",
           "`scored` is how many of the asked contigs the tool was willing to score; a",
           "dash means its output does not say. `%asked` is the call rate over the ask,",
           "never over the answer.",
           "",
           "| run | arm | asked | scored | called | % of asked | % of scored |",
           "|---|---|---:|---:|---:|---:|---:|"]
    for label, block in report["real"].items():
        for arm, c in block["census"].items():
            scored = "-" if c["scored"] is None else f"{c['scored']:,}"
            of_scored = ("-" if not c["scored"]
                         else f"{c['called'] / c['scored'] * 100:.2f}%")
            out.append(f"| {label} | {arm} | {c['asked']:,} | {scored} | "
                       f"{c['called']:,} | {c['called_frac']*100:.2f}% | {of_scored} |")
    for label, block in report["null"].items():
        c = block["census"]
        scored = "-" if c["scored"] is None else f"{c['scored']:,}"
        of_scored = "-" if not c["scored"] else f"{c['called']/c['scored']*100:.2f}%"
        out.append(f"| {label} | **shuffled {block['mirrors']}** | {c['asked']:,} | {scored} | "
                   f"{c['called']:,} | {c['called_frac']*100:.2f}% | {of_scored} |")

    if report.get("agreement"):
        for arm, rows in report["agreement"].items():
            out += ["", f"## Do two tools call the same contigs? (`{arm}`)", "",
                    "`expected` is what independence gives at the two measured rates,",
                    "|A||B|/N, which is the only thing a raw intersection can be read",
                    "against. `ratio` near 1 is two instruments finding unrelated things.",
                    "",
                    "| a | b | a calls | b calls | both | expected | ratio | Jaccard |",
                    "|---|---|---:|---:|---:|---:|---:|---:|"]
            for r in rows:
                rat = "-" if r["ratio"] is None else f"{r['ratio']:.2f}"
                jac = "-" if r["jaccard"] is None else f"{r['jaccard']:.4f}"
                out.append(f"| {r['a']} | {r['b']} | {r['a_calls']:,} | {r['b_calls']:,} | "
                           f"{r['both']:,} | {r['expected_if_independent']:,} | {rat} | "
                           f"{jac} |")
            out.append("")

    if report.get("known_positive"):
        out += ["", "## The known positive", "",
                "The withheld genome's contigs, which are viral by construction. A tool",
                "that reads nothing here has not earned its zero on the shuffled arm.",
                "A dash for a score is a contig the tool's output does not mention.",
                ""]
        contigs = sorted({c for b in report["known_positive"].values() for c in b["score"]})
        out += ["| run | asked | scored | called | "
                + " | ".join(f"score {c[:28]}" for c in contigs) + " |",
                "|---|---:|---:|---:|" + "---:|" * len(contigs)]
        for label, block in report["known_positive"].items():
            c = block["census"]
            scored = "-" if c["scored"] is None else f"{c['scored']}"
            cells = []
            for contig in contigs:
                val = block["score"].get(contig)
                cells.append("-" if val is None else f"{float(val):.3f}")
            out.append(f"| {label} | {c['asked']} | {scored} | {c['called']} | "
                       + " | ".join(cells) + " |")
        out.append("")

    if report["panel"]:
        out += ["", "## The divergence ladder", "",
                "Substitutions only, no indels, no selection, so each rung is an upper",
                "bound on what the tool retains at that distance. `r00` is the control.",
                ""]
        for label, block in report["panel"].items():
            out += [f"### {label}", "",
                    "| rung | asked | scored | called | % of asked |",
                    "|---|---:|---:|---:|---:|"]
            for rung in sorted(block["rungs"]):
                c = block["rungs"][rung]
                out.append(f"| {rung} | {c['asked']} | {c['scored']} | {c['called']} | "
                           f"{c['called_frac']*100:.1f}% |")
            out += ["", "Per genome, called over asked:", "",
                    "| accession | " + " | ".join(sorted(block["rungs"])) + " |",
                    "|---" * (1 + len(block["rungs"])) + "|"]
            accs = sorted({a for c in block["rungs"].values() for a in c["by_accession"]})
            for acc in accs:
                cells = []
                for rung in sorted(block["rungs"]):
                    cell = block["rungs"][rung]["by_accession"].get(
                        acc, {"asked": 0, "called": 0})
                    cells.append(f"{cell['called']}/{cell['asked']}")
                out.append(f"| {acc} | " + " | ".join(cells) + " |")
            out.append("")
    path.write_text("\n".join(out) + "\n")


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--work", type=Path, required=True, help="the arms directory")
    ap.add_argument("--panel", action="append", default=[], metavar="LABEL:TOOL:PATH",
                    help="the same tool over the divergence ladder")
    ap.add_argument("--out", type=Path, required=True)
    ap.add_argument("--seed", type=int, default=1)
    ap.add_argument("--covers", action="append", default=[], metavar="LABEL=ARM,ARM",
                    help="the arms this run actually searched. A run not given an arm gets "
                         "no row for it: a count of its calls that happen to fall inside "
                         "an arm it never searched is not a result about that arm, and "
                         "VirSorter2 is only ever handed two of them")
    ap.add_argument("--run", action="append", default=[], metavar="LABEL:TOOL:PATH",
                    help="a tool run over the `all` arm, e.g. jaeger_default:jaeger:/path")
    ap.add_argument("--null", action="append", default=[], metavar="LABEL:TOOL:PATH",
                    help="the same tool over the shuffled arm")
    ap.add_argument("--known-positive", action="append", default=[],
                    metavar="LABEL:TOOL:PATH",
                    help="the same tool over the withheld genome's contigs. A null says "
                         "what a tool reads on sequence carrying no information; this says "
                         "whether it reads anything on sequence known to be viral, and a "
                         "tool that misses it has not earned its zero on the pile")
    ap.add_argument("--known-positive-fasta", type=Path,
                    default=Path(__file__).resolve().parents[1]
                    / "results/holdout_cascade/holdout_contigs.fa")
    args = ap.parse_args()

    arms = arm_members(args.work)
    covers = {}
    for spec in args.covers:
        label, names = spec.split("=", 1)
        missing = [n for n in names.split(",") if n not in arms]
        if missing:
            raise SystemExit(f"--covers {label} names arms that do not exist: {missing}")
        covers[label] = {n: arms[n] for n in names.split(",")}
    lengths = {k: len(v) for k, v in read_fasta(args.work / "all.fa").items()}
    report = {"seed": args.seed, "real": {}, "null": {}, "panel": {},
              "known_positive": {}}

    for spec in args.run:
        label, tool, path = spec.split(":", 2)
        res = _parse(tool, path)
        searched = covers.get(label, arms)
        asked = {c for members in searched.values() for c in members}
        report["real"][label] = {"tool": tool, "table": res["table"],
                                 "rows": res["rows"],
                                 "searched": sorted(searched),
                                 "census": census(res, searched, lengths),
                                 "call_ids": sorted(res["calls"] & asked)}
    for spec in args.null:
        label, tool, path = spec.split(":", 2)
        res = _parse(tool, path)
        # The null carries the SAME contig names as the arm it mirrors, so its census is
        # that arm's membership - `all` only when the run searched the whole library.
        # Using `all` for a run that was handed 1,416 contigs would divide no false calls
        # by 45,180 and report a floor thirty times better than the one measured.
        null_arms = covers.get(label) or {"all": arms["all"]}
        name = sorted(null_arms)[0]
        report["null"][label] = {
            "tool": tool, "table": res["table"], "rows": res["rows"],
            "mirrors": name,
            "census": census(res, {name: null_arms[name]}, lengths)[name]}

    for spec in args.panel:
        label, tool, path = spec.split(":", 2)
        res = _parse(tool, path)
        report["panel"][label] = {"tool": tool, "table": res["table"],
                                  "rows": res["rows"],
                                  "rungs": panel_census(res, args.work)}

    if args.known_positive:
        kp = read_fasta(args.known_positive_fasta)
        kp_lengths = {k: len(v) for k, v in kp.items()}
        for spec in args.known_positive:
            label, tool, path = spec.split(":", 2)
            res = _parse(tool, path)
            report["known_positive"][label] = {
                "tool": tool, "table": res["table"], "rows": res["rows"],
                "fasta": str(args.known_positive_fasta),
                "census": census(res, {"holdout": sorted(kp)}, kp_lengths)["holdout"],
                "score": {k: res["score"].get(k) for k in sorted(kp)}}

    args.out.mkdir(parents=True, exist_ok=True)
    # The contig names behind each call rate, so the obvious next question - do two tools
    # call the SAME residue contigs - can be asked of committed files rather than of a
    # scratch tree that does not outlive the container.
    report["agreement"] = {arm: agreement(report, arms, arm)
                           for arm in ("pile_redefined", "all")}
    write_tables(args.out / "TABLES.md", report)
    calls_dir = args.out / "calls"
    calls_dir.mkdir(exist_ok=True)
    for label, block in report["real"].items():
        ids = block.pop("call_ids")
        (calls_dir / f"{label}.txt").write_text("".join(f"{c}\n" for c in ids))
    report["provenance"] = provenance.provenance(__file__)
    (args.out / f"calls_s{args.seed}.json").write_text(
        json.dumps(report, indent=2, sort_keys=True) + "\n")

    print(f"{'run':24} {'arm':17} {'asked':>7} {'scored':>7} {'called':>7} {'%asked':>7}")
    for label, block in report["real"].items():
        for arm, c in block["census"].items():
            pct = "" if c["called_frac"] is None else f"{c['called_frac']*100:6.2f}%"
            print(f"{label:24} {arm:17} {c['asked']:7} "
                  f"{str(c['scored']):>7} {c['called']:7} {pct:>7}")
    for label, block in report["null"].items():
        c = block["census"]
        pct = f"{c['called_frac']*100:6.2f}%"
        print(f"{label+' [NULL]':24} {('shuffled:'+block['mirrors']):17} {c['asked']:7} "
              f"{str(c['scored']):>7} {c['called']:7} {pct:>7}")
    for label, block in report["panel"].items():
        print(f"\n{label} on the divergence ladder")
        for rung in sorted(block["rungs"]):
            c = block["rungs"][rung]
            print(f"  {rung:9} asked {c['asked']:4} scored {c['scored']:4} "
                  f"called {c['called']:4} {c['called_frac']*100:6.1f}%")


if __name__ == "__main__":
    main()
