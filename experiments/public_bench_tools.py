#!/usr/bin/env python3
"""Run hapax's protein tier and the three published virus identifiers over the public
benchmark arms, recording both denominators for every one.

WHY A DRIVER AND NOT A SHELL LOOP. Three of the four tools decline to score part of what
they are handed, and the share they decline is the single largest term in this comparison:
at its defaults Jaeger scores 126 of 7,046 contigs and `results/opensource_bench/`
published its false-call rate over the rows it *wrote*, which is 1.8% of the arm. So every
row this script writes carries `asked` (sequences handed in), `answered` (sequences the
tool scored), and `called`, and the report prints rates over both. A rate over one
denominator is not comparable across these tools, and the flattering one is always the
tool's own.

WHAT "CALLED" MEANS PER TOOL. Unchanged from `experiments/opensource_bench_report.py`,
whose parsers are imported rather than re-typed:
  * `protein_tier`  DIAMOND blastx against the viral protein index, best bitscore per
                    sequence, at the production run's own `--operating-bitscore 50`.
  * `genomad`       a row in `*_virus_summary.tsv`, i.e. the default preset's post-
                    classification filters, reduced marker set unless stated.
  * `virsorter2`    a row in `final-viral-score.tsv` at `--min-score 0.5`, all five groups.
  * `jaeger`        `prediction == "phage"`, at BOTH flag settings, because the window is
                    the whole difference between two published ladders for that tool.

THE INDEX DATE IS AN ARM PROPERTY, NOT A TOOL PROPERTY. The protein tier is run once per
(arm, index date). The other three cannot be date-shifted at all, so each is run once per
arm and its single column is reused against all three hapax columns - which is the
asymmetry `experiments/public_benchmarks.json` declares, made visible in the table shape
rather than argued about in prose.
"""
from __future__ import annotations

import argparse
import json
import subprocess
import sys
import time
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))

import provenance
import search_hits
from opensource_bench_report import PARSERS, SCORED_EVERYTHING, ToolOutputMissing

#: The production run's contig-level floor, `classify_contigs.py --operating-bitscore`.
#: Imported in spirit from `opensource_bench_protein_tier.py`, which declares the same
#: constant for the same reason: the operating point belongs in the manifest, not inline.
OPERATING_BITSCORE = 50.0

#: Jaeger's two settings. Its `--min-len` below `--fsize` is silently overridden, so the
#: window has to move with it; and relaxing the window COSTS it on long clean genomes while
#: being the only thing that lets it see short real contigs. Neither is "Jaeger's fair
#: setting", so both run on every arm.
JAEGER_SETTINGS = {
    "jaeger_default": [],
    "jaeger_relaxed": ["--fsize", "500", "--stride", "400", "--min-len", "500"],
}

#: VirSorter2's default `--include-groups` is `dsDNAphage,ssDNA` only. On an RNA-dominated
#: benchmark that is the tool handicapped before it starts, so all five groups its database
#: carries are passed. NOT named `GROUPS` anywhere near bash: that is a readonly special
#: array there, and the silent expansion to `0` cost two restarts in `results/bench_matched/`.
VS2_GROUPS = "dsDNAphage,ssDNA,RNA,NCLDV,lavidaviridae"


def count_fasta(path: Path) -> tuple[int, int]:
    n = bp = 0
    with path.open() as fh:
        for line in fh:
            if line.startswith(">"):
                n += 1
            else:
                bp += len(line.strip())
    return n, bp


#: Jaeger exits 1 with this message when every record is below its window, which is a
#: REFUSAL of the whole arm and not a crash. It has to be told apart from a crash by its
#: text, because the exit status is the same: on `nonrefseq_RNA_b1500`, 365 contigs of
#: exactly 1,500 nt, Jaeger's default window declines all 365 and exits 1. Reporting that
#: as a failed run would hide the single largest term in this comparison - how much of an
#: arm a tool is willing to look at - and reporting it as "0 calls" would read as the tool
#: having looked and found nothing. It is recorded as `answered: 0` with this reason.
JAEGER_DECLINED_ALL = "are < 2000bp"


def _flat(text: str) -> str:
    """Collapse whitespace before matching a tool's message.

    Jaeger logs through a rich-style formatter that WRAPS its own error text to the
    terminal width, and the wrap point moves with the length of the input path printed
    beside it. So `are < 2000bp` arrives as `are` at the end of one line and `< 2000bp` at
    the start of the next, and a plain substring match on the sentence succeeds or fails
    depending on where the FASTA happens to live. It failed here on a path two characters
    longer than the one it was written against, and the refusal that should have been
    recorded as `answered: 0` stopped the stage instead.
    """
    return " ".join(text.split())


def run(cmd: list[str], log: Path, env: dict | None = None,
        tolerate: str | None = None) -> float:
    """Run a tool, or raise. `tolerate` is a known refusal message, never a blanket pass.

    A failed run is recorded as a failure and never as zero calls: an empty table and a
    tool that never ran look identical, and `results/bench_matched/` was built on the rule
    that "no significant hits" is an explicit census. `tolerate` exists for exactly one
    case - a tool that declines an entire arm for being below its length floor and reports
    that with a nonzero exit - and it matches on the message, so a different nonzero exit
    from the same tool still raises.
    """
    t0 = time.time()
    with log.open("w") as fh:
        proc = subprocess.run(cmd, stdout=fh, stderr=subprocess.STDOUT, env=env)
    if proc.returncode != 0:
        if tolerate and tolerate in _flat(log.read_text()):
            return round(time.time() - t0, 1)
        raise ToolOutputMissing(
            f"{cmd[0]} exited {proc.returncode}; see {log}. A failed run is recorded as a "
            f"failure, never as zero calls: an empty table and a tool that never ran look "
            f"identical, which is why this raises.")
    return round(time.time() - t0, 1)


def protein_tier(diamond: Path, db: Path, fa: Path, out: Path, threads: int,
                 bitscore: float = OPERATING_BITSCORE) -> dict:
    """One DIAMOND blastx with the production stage's flags, plus the identity axis.

    The per-sequence best hit's identity is kept here rather than recomputed later,
    because it IS the distance axis of this benchmark: `results/bench_matched/` had to
    convert a substitution rate into an amino-acid identity after the fact and could only
    do it by searching each rung against the panel's own proteins. Here the number falls
    out of the search that was already being run, against an index that does not contain
    the query.
    """
    hits = out.with_suffix(".tsv")
    t0 = time.time()
    # A completed hits table is reused. This run is 50-plus DIAMOND searches over a
    # container that can be interrupted, and re-searching an arm whose table is already
    # on disk is the difference between a restartable run and one that has to be babysat.
    # Reuse is keyed on the output path, which carries the index label and the arm, so a
    # table can only be reused for the pair that produced it. A PARTIAL table from an
    # interrupted search would be reused too, so the caller deletes the directory rather
    # than resuming into it after a kill; the one table that was mid-flight is named in
    # the run log.
    reused = hits.exists() and hits.stat().st_size > 0
    if not reused:
        cmd = [str(diamond), "blastx", "--db", str(db), "--query", str(fa),
               "--out", str(hits), *search_hits.outfmt_args(diamond=True),
               "--evalue", "10", "--sensitive", "--quiet", "--threads", str(threads)]
        subprocess.run(cmd, check=True)
    rows = search_hits.read_hits(hits, program="diamond_blastx")
    best: dict[str, dict] = {}
    for row in rows:
        q = row["qseqid"]
        if row["bitscore"] > best.get(q, {}).get("bitscore", float("-inf")):
            best[q] = row
    calls = {q for q, r in best.items() if r["bitscore"] >= bitscore}
    # Identity for EVERY query with any hit at all, not only the called ones. The bin a
    # query belongs in is the axis of this whole benchmark, and binning only the calls
    # would define the axis out of the population it is meant to stratify: the most
    # divergent queries are exactly the ones that fall below the call floor, and they
    # have to land in a bin of their own rather than vanishing from the denominator.
    # `--evalue 10` is the production stage's own setting, so "any hit" here is a weak
    # alignment and is NOT a call; `called` below says which ones cleared the floor.
    best_hit = {q: {"pident": float(r["pident"]), "bitscore": float(r["bitscore"]),
                    "length": int(r["length"]), "sseqid": r["sseqid"],
                    "called": q in calls}
                for q, r in best.items()}
    out.write_text("".join(f"{c}\n" for c in sorted(calls)))
    return {"tool": "protein_tier", "scored": SCORED_EVERYTHING, "calls": calls,
            "rows": len(rows), "best_hit": best_hit, "hits_reused": reused,
            "seconds": round(time.time() - t0, 1)}


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--sets", type=Path, required=True, help="public_bench_sets.py's --out")
    ap.add_argument("--out", type=Path, required=True)
    ap.add_argument("--work", type=Path, required=True)
    ap.add_argument("--seed", type=int, default=1)
    ap.add_argument("--threads", type=int, default=4)
    ap.add_argument("--diamond", type=Path, required=True)
    ap.add_argument("--index", action="append", default=[], metavar="LABEL=FASTA_OR_DMND",
                    help="a protein index date; repeatable. Each is built into a DIAMOND "
                         "database once and reused across arms.")
    ap.add_argument("--arm", action="append", default=[], metavar="LABEL",
                    help="an arm under <sets>/arms to run; repeatable")
    ap.add_argument("--protein-only-arm", action="append", default=[], metavar="LABEL",
                    help="an arm to run through the protein tier at every index date but "
                         "not through the three published tools (for cost)")
    ap.add_argument("--index-for-others", default=None,
                    help="which index label the three published tools are reported "
                         "against; they cannot be date-shifted, so this only labels them")
    ap.add_argument("--genomad", type=Path, default=None)
    ap.add_argument("--genomad-db", type=Path, default=None)
    ap.add_argument("--genomad-minimal", action="store_true",
                    help="use the 42,098-profile reduced marker set, which is the only "
                         "one that allocates in 15 GB. It exists on `annotate` only, so "
                         "the run becomes the six modules by hand.")
    ap.add_argument("--virsorter", type=Path, default=None)
    ap.add_argument("--virsorter-db", type=Path, default=None)
    ap.add_argument("--virsorter-min-len", type=int, default=1500,
                    help="VirSorter2's own paper works at 1,500 nt and the tool costs "
                         "8m45s per 500 contigs; an arm is run at this floor and the "
                         "refusal is recorded, never filled in from the calls")
    ap.add_argument("--jaeger", type=Path, default=None)
    ap.add_argument("--skip-published-tools", action="store_true")
    args = ap.parse_args()

    args.out.mkdir(parents=True, exist_ok=True)
    args.work.mkdir(parents=True, exist_ok=True)
    arms_dir = args.sets / "arms"
    manifest: dict = {"seed": args.seed, "operating_bitscore": OPERATING_BITSCORE,
                      "vs2_groups": VS2_GROUPS,
                      "jaeger_settings": JAEGER_SETTINGS,
                      "index_for_published_tools": args.index_for_others,
                      "indexes": {}, "arms": {}, "results": {}}

    # ---- one DIAMOND database per index date ----------------------------------------
    dbs = {}
    for spec in args.index:
        label, path = spec.split("=", 1)
        src = Path(path)
        db = args.work / f"idx_{label}"
        if not db.with_suffix(".dmnd").exists():
            t0 = time.time()
            subprocess.run([str(args.diamond), "makedb", "--in", str(src), "-d", str(db),
                            "--quiet", "--threads", str(args.threads)], check=True)
            secs = round(time.time() - t0, 1)
        else:
            secs = 0.0
        n = sum(1 for line in (src.open() if src.suffix != ".gz" else __import__("gzip")
                               .open(src, "rt")) if line.startswith(">"))
        dbs[label] = db
        manifest["indexes"][label] = {"source": str(src), "proteins": n,
                                      "makedb_seconds": secs}
        print(f"index {label}: {n} proteins", flush=True)

    all_arms = list(dict.fromkeys(args.arm + args.protein_only_arm))
    for arm in all_arms:
        fa = arms_dir / f"{arm}.fna"
        if not fa.exists():
            raise SystemExit(f"{fa} does not exist; public_bench_sets.py did not build it")
        n, bp = count_fasta(fa)
        manifest["arms"][arm] = {"asked": n, "bp": bp, "fasta": str(fa)}

    # ---- the protein tier, every arm at every index date ----------------------------
    for label, db in dbs.items():
        for arm in all_arms:
            key = f"protein_tier@{label}/{arm}"
            print(f"=== {key}", flush=True)
            res = protein_tier(args.diamond, db, arms_dir / f"{arm}.fna",
                               args.out / f"calls_protein_tier_{label}_{arm}.txt",
                               args.threads)
            manifest["results"][key] = {
                "tool": "protein_tier", "index": label, "arm": arm,
                "asked": manifest["arms"][arm]["asked"],
                "answered": manifest["arms"][arm]["asked"],  # blastx searches everything
                "answered_note": "DIAMOND imposes no length floor, so `answered` equals "
                                 "`asked`. That is a different statement from a tool whose "
                                 "output does not say, which is recorded as null.",
                "called": len(res["calls"]), "hit_rows": res["rows"],
                "hits_reused": res["hits_reused"], "seconds": res["seconds"]}
            (args.out / f"besthit_{label}_{arm}.json").write_text(
                json.dumps(res["best_hit"], indent=0, sort_keys=True) + "\n")

    # ---- the three published tools, once per arm -------------------------------------
    if not args.skip_published_tools:
        for arm in args.arm:
            fa = arms_dir / f"{arm}.fna"
            if args.jaeger:
                for name, extra in JAEGER_SETTINGS.items():
                    od = args.work / f"{name}_{arm}"
                    od.mkdir(parents=True, exist_ok=True)
                    # `predict`, not `run`: the subcommand is what experiments/opensource_bench_jaeger.sh
                    # already uses, and `jaeger run` exits 2 with a usage message.
                    log = args.out / f"log_{name}_{arm}.txt"
                    # Cached on the tool's own output, like the DIAMOND hits: this run is
                    # dozens of tool invocations in a container that can be interrupted,
                    # and the alternative to reuse is a run that has to be babysat. A
                    # cache hit is recorded in the row so a reader can tell.
                    #
                    # THE CACHE DECISION IS A PROPERTY OF `--work`, NEVER OF `--out`.
                    # Jaeger refuses to write into a directory that already holds its
                    # output and exits 1 with "output file exists", so a decision taken
                    # from the log in `--out` desynchronises the moment the same arm is
                    # re-run under a different `--out` - which is exactly what happened:
                    # the arm had run once with its log in another directory, the predicate
                    # read "not done", and Jaeger then refused the work directory it had
                    # itself filled. A refusal of the whole arm leaves no table at all, so
                    # it gets a marker file in the same work directory rather than being
                    # inferred from a log that may not be beside it.
                    declined_marker = od / "jaeger_declined_whole_arm.txt"
                    done = declined_marker.exists() or any(od.rglob("*_jaeger.tsv"))
                    secs = 0.0 if done else run(
                        [str(args.jaeger), "predict", "-i", str(fa), "-o", str(od),
                         *extra], log, tolerate=JAEGER_DECLINED_ALL)
                    if not done and log.exists() and \
                            JAEGER_DECLINED_ALL in _flat(log.read_text()):
                        declined_marker.write_text(
                            f"{JAEGER_DECLINED_ALL}\narm={arm}\nsetting={name}\n"
                            "Jaeger exits 1 and writes nothing when every record in the "
                            "input is below its window. This file is that refusal, kept "
                            "beside the work directory so a re-run under a different "
                            "--out reads it as a refusal rather than as work still to do."
                            "\n")
                    if declined_marker.exists():
                        row = {"tool": "jaeger", "setting": name, "arm": arm,
                               "asked": manifest["arms"][arm]["asked"],
                               "answered": 0, "called": 0, "seconds": secs,
                               "reused": done,
                               "answered_note": "Jaeger declined the entire arm: every "
                                                "record is below its window. An explicit "
                                                "refusal census, not a zero."}
                    else:
                        p = PARSERS["jaeger"](od)
                        row = {"tool": "jaeger", "setting": name, "arm": arm,
                               "asked": manifest["arms"][arm]["asked"],
                               "answered": len(p["scored"]), "called": len(p["calls"]),
                               "seconds": secs, "reused": done}
                        (args.out / f"calls_{name}_{arm}.txt").write_text(
                            "".join(f"{c}\n" for c in sorted(p["calls"])))
                    manifest["results"][f"{name}/{arm}"] = row
                    print(json.dumps(row), flush=True)
            if args.genomad:
                od = args.work / f"genomad_{arm}"
                od.mkdir(parents=True, exist_ok=True)
                summary = list(od.rglob("*_virus_summary.tsv"))
                secs = 0.0 if summary else genomad_run(args, fa, od, arm)
                p = PARSERS["genomad"](od)
                manifest["results"][f"genomad/{arm}"] = {
                    "tool": "genomad", "arm": arm,
                    "marker_set": "reduced_42098" if args.genomad_minimal else "full",
                    "asked": manifest["arms"][arm]["asked"],
                    "answered": len(p["scored"]), "called": len(p["calls"]),
                    "seconds": secs, "reused": bool(summary)}
                (args.out / f"calls_genomad_{arm}.txt").write_text(
                    "".join(f"{c}\n" for c in sorted(p["calls"])))
                print(json.dumps(manifest["results"][f"genomad/{arm}"]), flush=True)
            if args.virsorter:
                od = args.work / f"vs2_{arm}"
                # Explicitly cached, for an honest `seconds`. VirSorter2 drives snakemake,
                # which already skips a rule whose output exists, so a re-entered arm
                # finishes in seconds and would be recorded as a tool that scored 934
                # genomes in twelve of them. Stating the reuse is the difference between a
                # cheap re-run and a benchmark that quietly claims a speed it never had.
                done = (od / "final-viral-score.tsv").exists()
                secs = 0.0 if done else run(
                    [str(args.virsorter), "run", "-w", str(od), "-i", str(fa),
                     "-j", str(args.threads), "--min-score", "0.5",
                     "--min-length", str(args.virsorter_min_len),
                     "--include-groups", VS2_GROUPS, "--use-conda-off", "all"],
                    args.out / f"log_vs2_{arm}.txt")
                p = PARSERS["virsorter2"](od)
                manifest["results"][f"virsorter2/{arm}"] = {
                    "tool": "virsorter2", "arm": arm,
                    "min_length": args.virsorter_min_len,
                    "asked": manifest["arms"][arm]["asked"],
                    "answered": None if p["scored"] is None else len(p["scored"]),
                    "answered_note": "null means VirSorter2's featurisation table is "
                                     "absent, so how much of the arm it was willing to "
                                     "score is unknown. It is not filled in from the "
                                     "calls: a refusal and a negative are different.",
                    "called": len(p["calls"]), "seconds": secs, "reused": done}
                (args.out / f"calls_virsorter2_{arm}.txt").write_text(
                    "".join(f"{c}\n" for c in sorted(p["calls"])))
                print(json.dumps(manifest["results"][f"virsorter2/{arm}"]), flush=True)

    manifest["provenance"] = provenance.provenance(__file__)
    # A manifest is per INVOCATION, so a second invocation sharing one --out silently
    # replaces the first one's results and the directory still looks complete. That
    # happened: the comparator stage ran two arm sets into one --out in a loop and the
    # report then read 48 of 88 rows, with the 40 missing ones being exactly the headline
    # arms. Refuse rather than overwrite, and name what would have been lost - an arm that
    # was measured and then dropped from the manifest is indistinguishable from an arm
    # that was never asked for.
    out_path = args.out / f"tools_s{args.seed}.json"
    if out_path.exists():
        prior = json.loads(out_path.read_text()).get("results", {})
        lost = sorted(set(prior) - set(manifest["results"]))
        if lost:
            raise SystemExit(
                f"{out_path} already holds {len(lost)} tool-arm result(s) this invocation "
                f"did not measure, and writing would drop them: {lost[:6]}"
                f"{' ...' if len(lost) > 6 else ''}. Give this invocation its own --out, "
                f"or pass every arm in one invocation. A manifest missing an arm that was "
                f"measured reads the same as one for an arm nobody asked about.")
    out_path.write_text(
        json.dumps(manifest, indent=2, sort_keys=True) + "\n")
    print(f"wrote {args.out}/tools_s{args.seed}.json "
          f"({len(manifest['results'])} tool-arm results)")


def genomad_run(args, fa: Path, od: Path, arm: str) -> float:
    """geNomad, as six modules when the reduced marker set is in play.

    `--use-minimal-db` exists on `genomad annotate` and NOT on `end-to-end`, and
    `--cleanup` exists on `annotate` and `find-proviruses` and not on the other four, which
    under `&&` chaining leaves a directory holding two of six modules' outputs and no
    aggregated table. Both traps are recorded in TOOLS.md; the parser raises on the
    resulting half-built directory rather than reporting zero calls.
    """
    g, db = str(args.genomad), str(args.genomad_db)
    t = str(args.threads)
    common = ["-t", t]
    if not args.genomad_minimal:
        return run([g, "end-to-end", str(fa), str(od), db, *common],
                   args.out / f"log_genomad_{arm}.txt")
    # `-t` (threads) exists on the four modules that search or score and NOT on
    # `aggregated-classification` or `summary`, which answer `No such option '-t'` and
    # exit 2. Same family as the `--cleanup` trap already in TOOLS.md: a flag that is
    # valid on some modules and not others, which under chaining leaves a directory
    # holding four of six modules' outputs and no aggregated table.
    steps = [
        [g, "annotate", str(fa), str(od), db, "--use-minimal-db", *common],
        [g, "find-proviruses", str(fa), str(od), db, *common],
        [g, "marker-classification", str(fa), str(od), db, *common],
        [g, "nn-classification", str(fa), str(od), *common],
        [g, "aggregated-classification", str(fa), str(od)],
        [g, "summary", str(fa), str(od)],
    ]
    total = 0.0
    for i, step in enumerate(steps):
        total += run(step, args.out / f"log_genomad_{arm}_{i}_{step[1]}.txt")
    return round(total, 1)


if __name__ == "__main__":
    main()
