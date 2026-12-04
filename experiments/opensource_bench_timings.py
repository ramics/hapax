"""Wall time per tool per arm, read out of each tool's own log rather than typed.

WHY THIS IS A SCRIPT AND NOT A TABLE IN THE REPORT. A runtime is the one number in this
benchmark that cannot be re-derived from a committed script and a seed - it is a property
of the machine the run happened on - so the temptation is to type it into the prose, which
is exactly how this repo has had claims drift from its outputs. The compromise: the
numbers are parsed from the artefacts the runs left behind, every row names the file it
came from, and the machine is recorded beside the seconds. A row with no source file is
not written at all.

WHAT A ROW IS NOT. It is not a benchmark of the tools against each other at equal work:
the arms differ in size, VirSorter2 was handed 1,416 contigs where geNomad was handed
45,180, and three of the four tools ran on a 4 vCPU container while geNomad's full-database
arm ran on an 8 vCPU instance. Per-arm seconds beside the arm's own size is the readable
form, and `asked` comes from the census, not from here.
"""
from __future__ import annotations

import argparse
import json
import re
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))

import provenance

#: `TIMING <label> <n>s [ok|FAILED]`, which both shell runners echo per arm.
TIMING = re.compile(r"^TIMING (\S+) (\d+)s(?: (ok|FAILED))?$")
#: Jaeger prints its own wall clock at the end of the prediction loop.
JAEGER_WALL = re.compile(r"wall time\(s\) : ([0-9.]+)")


def from_shell_log(path: Path, machine: str) -> list[dict]:
    """The runner's own per-arm echo, with `set -x` lines excluded.

    `set -x` echoes the `echo TIMING ...` command itself before running it, so a naive
    grep reads every arm twice. Matching the line anchored at `TIMING` drops the traced
    copy, which starts with `+ echo`.
    """
    rows = []
    for line in path.read_text(errors="replace").splitlines():
        m = TIMING.match(line.strip())
        if m:
            rows.append({"arm": m.group(1), "seconds": int(m.group(2)),
                         "status": m.group(3) or "ok", "machine": machine,
                         "source": str(path)})
    if not rows:
        raise SystemExit(f"{path} holds no TIMING lines: it is not a runner log")
    return rows


def from_jaeger(bench: Path, machine: str) -> list[dict]:
    rows = []
    for log in sorted(bench.glob("jaeger_*/*/*_jaeger.log")):
        walls = JAEGER_WALL.findall(log.read_text(errors="replace"))
        if not walls:
            raise SystemExit(f"{log} records no wall time")
        # Two are printed: the model load and the prediction loop. The run is the last.
        rows.append({"arm": log.parent.parent.name, "seconds": round(float(walls[-1])),
                     "status": "ok", "machine": machine, "source": str(log)})
    if not rows:
        raise SystemExit(f"no jaeger logs under {bench}")
    return rows


def from_ec2(path: Path, machine: str) -> list[dict]:
    rows = []
    for line in path.read_text().splitlines():
        if not line.strip():
            continue
        rec = json.loads(line)
        rows.append({"arm": f"gn_full_{rec['arm']}", "seconds": rec["seconds"],
                     "status": rec["status"], "machine": machine, "source": str(path)})
    return rows


def from_protein_tier(path: Path, machine: str, prefix: str) -> list[dict]:
    doc = json.loads(path.read_text())
    return [{"arm": f"{prefix}_{arm}", "seconds": round(res["seconds"]), "status": "ok",
             "machine": machine, "source": str(path)}
            for arm, res in sorted(doc["arms"].items())]


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--bench", type=Path, required=True, help="the scratch run tree")
    ap.add_argument("--out", type=Path, required=True)
    ap.add_argument("--seed", type=int, default=1)
    ap.add_argument("--container", default="4 vCPU / 15 GB container")
    ap.add_argument("--instance", default="r6i.2xlarge, 8 vCPU / 64 GB")
    ap.add_argument("--note", action="append", default=[], metavar="ARM=TEXT",
                    help="why an arm reads as it does, where the runner cannot know. A "
                         "`FAILED` status means the runner saw a non-zero exit, which does "
                         "NOT distinguish a tool that crashed from a run an operator "
                         "killed, and reporting the second as the first would be a claim "
                         "about somebody else's tool that is not true")
    args = ap.parse_args()

    b, c = args.bench, args.container
    rows: list[dict] = []
    rows += [{**r, "tool": "jaeger"} for r in from_jaeger(b, c)]
    rows += [{**r, "tool": "genomad_reduced"}
             for r in from_shell_log(b / "genomad_mini.log", c)]
    rows += [{**r, "tool": "virsorter2"} for r in from_shell_log(b / "vs2_runs.log", c)]
    rows += [{**r, "tool": "genomad_full"}
             for r in from_ec2(b / "ec2/timings.jsonl", args.instance)]
    rows += [{**r, "tool": "protein_tier"}
             for r in from_protein_tier(b / "protein_tier/protein_tier_s1.json", c, "pt")]
    rows += [{**r, "tool": "protein_tier_heldout_index"}
             for r in from_protein_tier(
                 b / "protein_tier_heldout/protein_tier_s1.json", c, "pt_heldout")]

    notes = dict(spec.split("=", 1) for spec in args.note)
    unknown = sorted(set(notes) - {r["arm"] for r in rows})
    if unknown:
        raise SystemExit(f"--note names arms that did not run: {unknown}")
    for r in rows:
        r["note"] = notes.get(r["arm"], "")

    args.out.mkdir(parents=True, exist_ok=True)
    cols = ("tool", "arm", "seconds", "status", "machine", "note", "source")
    lines = ["\t".join(cols)]
    lines += ["\t".join(str(r[k]) for k in cols) for r in rows]
    (args.out / "timings.tsv").write_text("\n".join(lines) + "\n")
    (args.out / f"timings_s{args.seed}.json").write_text(json.dumps(
        {"rows": rows, "provenance": provenance.provenance(__file__)},
        indent=2, sort_keys=True) + "\n")
    print(f"{len(rows)} rows -> {args.out}/timings.tsv")


if __name__ == "__main__":
    main()
