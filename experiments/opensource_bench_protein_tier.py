"""The cascade's own protein tier, re-run over the benchmark's arms so it has a column.

WHY THIS EXISTS. Imo's instruction for the benchmark was to use the same denominator across
tools, and the cascade's committed numbers cannot supply one: they come from a production
run over the real library, with no shuffled arm at contig level, no divergence ladder, and
no run over the withheld genome at this stage's operating point. Comparing a tool measured
on five arms against a cascade measured on one would put every difference between them in
whichever arm the reader happened to look at.

WHAT THIS IS AND IS NOT. It is tier 1's protein route only - DIAMOND blastx against the
722,823 RefSeq viral proteins, best bitscore per contig, called at the production run's own
`--operating-bitscore 50.0` - which is the route that produced 5,804 of the production run's
20,738 identifications and the only one of the three that answers "viral" rather than
"named". It is NOT the cascade: Kraken2's 16 GB database and the SILVA minimap2 index are
33 GB that this container does not hold, so the rRNA and taxonomic routes are absent here
and the whole-cascade figures stay as `results/prod_SRR34217566/` reports them. A column
from this script is therefore labelled `protein_tier`, never `hapax`.

THE SAME INDEX, CHECKED. `viral.1.protein.faa.gz` from the RefSeq viral release holds
722,823 sequences, which is the count `results/family_sort/` and `results/known_positive/`
both record for the index the production run searched. The other three parts of that
release path do not exist and answer with an HTML 404 that `gzip` rejects - worth knowing,
because a loop that fetched four parts and counted the sequences in whichever ones parsed
would have built a different index and said nothing.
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

#: The production run's own contig-level floor, `classify_contigs.py --operating-bitscore`.
#: Not retyped as a bare 50 anywhere below: the operating point belongs in the manifest.
OPERATING_BITSCORE = 50.0


def run_arm(diamond: Path, db: Path, fa: Path, out: Path, threads: int) -> dict:
    """One DIAMOND blastx, with the production stage's flags and nothing else added."""
    t0 = time.time()
    cmd = [str(diamond), "blastx", "--db", str(db), "--query", str(fa), "--out", str(out),
           *search_hits.outfmt_args(diamond=True),
           "--evalue", "10", "--sensitive", "--quiet", "--threads", str(threads)]
    subprocess.run(cmd, check=True)
    rows = search_hits.read_hits(out, program="diamond_blastx")
    best: dict[str, float] = {}
    for row in rows:
        q = row["qseqid"]
        if row["bitscore"] > best.get(q, float("-inf")):
            best[q] = row["bitscore"]
    called = sorted(q for q, b in best.items() if b >= OPERATING_BITSCORE)
    return {"fasta": str(fa), "hits": len(rows), "queries_with_any_hit": len(best),
            "called": len(called), "seconds": round(time.time() - t0, 1),
            "called_ids": called}


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--work", type=Path, required=True)
    ap.add_argument("--out", type=Path, required=True)
    ap.add_argument("--db", type=Path, required=True, help="the viral .dmnd index")
    ap.add_argument("--diamond", type=Path, required=True)
    ap.add_argument("--threads", type=int, default=4)
    ap.add_argument("--seed", type=int, default=1)
    ap.add_argument("--arm", action="append", default=[], metavar="LABEL=PATH",
                    help="an arm to search; repeatable")
    args = ap.parse_args()

    args.out.mkdir(parents=True, exist_ok=True)
    manifest = {"seed": args.seed, "operating_bitscore": OPERATING_BITSCORE, "arms": {}}
    for spec in args.arm:
        label, path = spec.split("=", 1)
        print(f"=== {label} ===", flush=True)
        res = run_arm(args.diamond, args.db, Path(path),
                      args.out / f"hits_{label}.tsv", args.threads)
        (args.out / f"calls_{label}.txt").write_text(
            "".join(f"{c}\n" for c in res.pop("called_ids")))
        manifest["arms"][label] = res
        print(json.dumps(res), flush=True)
    manifest["provenance"] = provenance.provenance(__file__)
    (args.out / f"protein_tier_s{args.seed}.json").write_text(
        json.dumps(manifest, indent=2, sort_keys=True) + "\n")


if __name__ == "__main__":
    main()
