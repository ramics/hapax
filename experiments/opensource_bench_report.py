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
    agg = [p for p in outdir.rglob("*_aggregated_classification.tsv")]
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
    score = workdir / "final-viral-score.tsv"
    rows = _tsv(score)
    # VirSorter2 renames sequences with ||full or ||partial suffixes.
    calls = {r["seqname"].split("||")[0] for r in rows}
    return {"tool": "virsorter2", "table": str(score), "scored": None, "calls": calls,
            "rows": len(rows),
            "score": {r["seqname"].split("||")[0]: float(r["max_score"]) for r in rows}}


PARSERS = {"jaeger": parse_jaeger, "genomad": parse_genomad,
           "virsorter2": parse_virsorter2}


def arm_members(work: Path) -> dict[str, list[str]]:
    out = {}
    for path in sorted(work.glob("members_*.txt")):
        out[path.stem[len("members_"):]] = [l.strip() for l in path.open() if l.strip()]
    if "all" not in out:
        raise ToolOutputMissing(f"no arm membership files in {work}")
    return out


def census(result: dict, arms: dict[str, list[str]], lengths: dict[str, int]) -> dict:
    """Calls over contigs ASKED, per arm and per length band, plus the refusal census."""
    out = {}
    for arm, members in arms.items():
        asked = len(members)
        called = sum(1 for m in members if m in result["calls"])
        scored = (None if result["scored"] is None
                  else sum(1 for m in members if m in result["scored"]))
        bands = {}
        for lo, hi in BANDS:
            key = f"{lo}-{hi}" if hi < 10**9 else f"{lo}+"
            in_band = [m for m in members if lo <= lengths[m] < hi]
            bands[key] = {
                "asked": len(in_band),
                "called": sum(1 for m in in_band if m in result["calls"]),
                "scored": (None if result["scored"] is None
                           else sum(1 for m in in_band if m in result["scored"])),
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
    out: dict[str, dict] = {}
    for row in rows:
        key = "shuffled" if row["arm"] == "shuffled" else f"r{int(float(row['rate'])*100):02d}"
        cell = out.setdefault(key, {"asked": 0, "called": 0, "scored": 0,
                                    "by_accession": {}})
        cell["asked"] += 1
        called = row["name"] in result["calls"]
        cell["called"] += int(called)
        if result["scored"] is not None and row["name"] in result["scored"]:
            cell["scored"] += 1
        acc = cell["by_accession"].setdefault(row["accession"], {"asked": 0, "called": 0})
        acc["asked"] += 1
        acc["called"] += int(called)
    for cell in out.values():
        cell["called_frac"] = cell["called"] / cell["asked"] if cell["asked"] else None
    return out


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
        out.append(f"| {label} | **shuffled null** | {c['asked']:,} | {scored} | "
                   f"{c['called']:,} | {c['called_frac']*100:.2f}% | {of_scored} |")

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
    ap.add_argument("--run", action="append", default=[], metavar="LABEL:TOOL:PATH",
                    help="a tool run over the `all` arm, e.g. jaeger_default:jaeger:/path")
    ap.add_argument("--null", action="append", default=[], metavar="LABEL:TOOL:PATH",
                    help="the same tool over the shuffled arm")
    args = ap.parse_args()

    arms = arm_members(args.work)
    lengths = {k: len(v) for k, v in read_fasta(args.work / "all.fa").items()}
    report = {"seed": args.seed, "real": {}, "null": {}, "panel": {}}

    for spec in args.run:
        label, tool, path = spec.split(":", 2)
        res = PARSERS[tool](Path(path))
        report["real"][label] = {"tool": tool, "table": res["table"],
                                 "rows": res["rows"],
                                 "census": census(res, arms, lengths)}
    for spec in args.null:
        label, tool, path = spec.split(":", 2)
        res = PARSERS[tool](Path(path))
        # The null is the same 45,180 names, so the `all` arm is the whole census.
        report["null"][label] = {
            "tool": tool, "table": res["table"], "rows": res["rows"],
            "census": census(res, {"all": arms["all"]}, lengths)["all"]}

    for spec in args.panel:
        label, tool, path = spec.split(":", 2)
        res = PARSERS[tool](Path(path))
        report["panel"][label] = {"tool": tool, "table": res["table"],
                                  "rows": res["rows"],
                                  "rungs": panel_census(res, args.work)}

    args.out.mkdir(parents=True, exist_ok=True)
    write_tables(args.out / "TABLES.md", report)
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
        print(f"{label+' [NULL]':24} {'shuffled(all)':17} {c['asked']:7} "
              f"{str(c['scored']):>7} {c['called']:7} {pct:>7}")
    for label, block in report["panel"].items():
        print(f"\n{label} on the divergence ladder")
        for rung in sorted(block["rungs"]):
            c = block["rungs"][rung]
            print(f"  {rung:9} asked {c['asked']:4} scored {c['scored']:4} "
                  f"called {c['called']:4} {c['called_frac']*100:6.1f}%")


if __name__ == "__main__":
    main()
