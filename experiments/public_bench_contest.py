#!/usr/bin/env python3
"""The production rule's column on the public-benchmark arms, so that what is compared is
hapax as it now stands rather than the route its own report has already superseded.

WHY THIS EXISTS. `experiments/public_bench_tools.py` scores hapax's **protein tier** -
DIAMOND blastx at the production operating bitscore - because that is the column
`results/bench_matched/` reports and the only one a reader can line up against it. But
`results/region_contest/` then replaced the bare threshold with a rule: a viral call stands
only where the best viral HSP over a region beats the best **cellular** HSP overlapping it,
and that cut the false-call rate on real protein-coding background from 17.53% to 1.56%.
Benchmarking the pre-rule route against three published tools would be comparing hapax to
them on a route hapax no longer ships, and the direction of that error is known: it
flatters hapax on sensitivity and punishes it on specificity. Both columns are therefore
reported side by side on every arm this script is run over.

THE COMPARATOR IS THE CONTROLLED INDEX AND THIS IS NOT A TECHNICALITY. Swiss-Prot as
shipped is 3.14% viral by entry - 18,111 of 576,073 - and on known viral genomes 5,982 of
5,982 of its significant rows hit one of those entries. Comparing a viral hit against it on
genuine viral sequence is virus-against-virus, decided by whichever index happens to hold
the nearer relative, so the comparator is `sprot_nonviral`: the same release with those
entries dropped. `region_contest.py` refuses a comparator declared `viral` at preflight,
and the name filter here is the same name filter, applied in one place.

THE RULE IS NOT RE-DERIVED HERE. `experiments/region_contest.json` declares the rule, the
grid and the production point, pre-registered before that panel was measured under it, and
`region_contest.production_point()` is read rather than retyped. A threshold chosen after
seeing a result is not a threshold.
"""
from __future__ import annotations

import argparse
import gzip
import json
import subprocess
import sys
import time
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))

import provenance
import region_contest
import search_hits

#: What Swiss-Prot CALLS viral. A name test, and nothing more: it removes the entries whose
#: description names a virus, phage, viridae or viroid, which is what makes the remainder
#: usable as a cellular comparator. It does not make Swiss-Prot non-viral and it is not a
#: claim about any entry's biology.
VIRAL_NAMES = ("virus", "phage", "viridae", "viroid")


def build_nonviral(sprot_gz: Path, out_fa: Path) -> dict:
    kept = dropped = 0
    with gzip.open(sprot_gz, "rt") as fh, out_fa.open("w") as out:
        write = False
        for line in fh:
            if line.startswith(">"):
                write = not any(n in line.lower() for n in VIRAL_NAMES)
                kept += write
                dropped += not write
            if write:
                out.write(line)
    if dropped == 0:
        raise SystemExit(
            f"{sprot_gz}: the name filter removed nothing, so this comparator is "
            f"Swiss-Prot as shipped and the contest would be virus against virus on "
            f"exactly the material the rule must not reject")
    return {"kept": kept, "dropped": dropped,
            "filter": "description names " + "/".join(VIRAL_NAMES),
            "what_this_is_not": "a claim that the remainder contains no viral protein; it "
                                "is what Swiss-Prot calls viral, removed by name"}


def names_of(fa: Path) -> list[str]:
    return [l[1:].split()[0] for l in fa.open() if l.startswith(">")]


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--sets", type=Path, required=True)
    ap.add_argument("--protein", type=Path, required=True,
                    help="public_bench_tools.py --out: its viral hits TSVs are reused")
    ap.add_argument("--out", type=Path, required=True)
    ap.add_argument("--work", type=Path, required=True)
    ap.add_argument("--sprot-gz", type=Path, required=True)
    ap.add_argument("--diamond", type=Path, required=True)
    ap.add_argument("--index", required=True,
                    help="which index label's viral hits to contest, e.g. r222")
    ap.add_argument("--arm", action="append", default=[], required=True)
    ap.add_argument("--threads", type=int, default=4)
    ap.add_argument("--seed", type=int, default=1)
    ap.add_argument("--operating-bitscore", type=float, default=50.0)
    args = ap.parse_args()

    args.out.mkdir(parents=True, exist_ok=True)
    args.work.mkdir(parents=True, exist_ok=True)
    overlap, margin = region_contest.production_point()
    manifest = {"seed": args.seed, "index": args.index,
                # `the_rule`, not `rule`: the key the declaration actually uses. A KeyError here
                # stopped the stage, which is the right failure - reading the rule out of the
                # declaration rather than restating it is the point of the file.
                "rule": region_contest.rule()["the_rule"],
                "production_point": {"overlap": overlap, "margin_bits": margin},
                "operating_bitscore": args.operating_bitscore, "arms": {}}

    nonviral = args.work / "sprot_nonviral.fasta"
    if not nonviral.exists():
        manifest["comparator"] = build_nonviral(args.sprot_gz, nonviral)
    else:
        manifest["comparator"] = {"reused": str(nonviral)}
    db = args.work / "sprot_nonviral"
    if not db.with_suffix(".dmnd").exists():
        subprocess.run([str(args.diamond), "makedb", "--in", str(nonviral), "-d", str(db),
                        "--quiet", "--threads", str(args.threads)], check=True)

    for arm in args.arm:
        fa = args.sets / "arms" / f"{arm}.fna"
        viral_hits = args.protein / f"calls_protein_tier_{args.index}_{arm}.tsv"
        if not viral_hits.exists():
            raise SystemExit(
                f"{viral_hits} is missing: the protein tier has not been run over {arm} at "
                f"index {args.index}, and a contest with no viral side would report every "
                f"arm as zero calls while looking like a measurement")
        cell_hits = args.out / f"cellular_{arm}.tsv"
        t0 = time.time()
        if not cell_hits.exists():
            subprocess.run([str(args.diamond), "blastx", "--db", str(db), "--query",
                            str(fa), "--out", str(cell_hits),
                            *search_hits.outfmt_args(diamond=True), "--evalue", "10",
                            "--sensitive", "--quiet", "--threads", str(args.threads)],
                           check=True)
        viral = region_contest.read_hsps(viral_hits)
        cellular = region_contest.read_hsps(cell_hits)
        res = region_contest.apply_arm(
            names_of(fa), viral, cellular, overlap=overlap, margin=margin,
            operating_bitscore=args.operating_bitscore)
        (args.out / f"calls_region_contest_{args.index}_{arm}.txt").write_text(
            "".join(f"{c}\n" for c in res.pop("kept")))
        (args.out / f"lost_region_contest_{args.index}_{arm}.txt").write_text(
            "".join(f"{c}\n" for c in res.pop("lost")))
        res["seconds"] = round(time.time() - t0, 1)
        manifest["arms"][arm] = res
        print(json.dumps({arm: {k: v for k, v in res.items() if k != "hsp_strata"}}),
              flush=True)

    manifest["provenance"] = provenance.provenance(__file__)
    (args.out / f"contest_s{args.seed}.json").write_text(
        json.dumps(manifest, indent=2, sort_keys=True) + "\n")
    print(f"wrote {args.out}/contest_s{args.seed}.json")


if __name__ == "__main__":
    main()
