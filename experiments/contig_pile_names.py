"""Name a tier of a committed run's assembly, so another stage can be pointed at it.

WHY THIS EXISTS. `family_sort.py` takes `--names` as a run's `contigs.jsonl`, which a
production run writes for ONE tier: the unidentified pile. The arms that pile needs as
comparators are the OTHER tiers of the same run -- the contigs the cascade did identify,
and the ribosomal ones -- and those have no names file, only their rows in
`removal_evidence.tsv`. Writing them out by hand in each caller is how two scripts come to
disagree about what "identified" meant, so the tier membership is derived in one place,
from the evidence table the run committed, and written in the shape the consumer already
reads.

The tier a contig is in is the `tier` column of `removal_evidence.tsv`, and a contig
absent from that table was not removed by any route: that is the pile. So the three tiers
partition the assembly, and this script asserts that rather than assuming it -- a contig
counted in two tiers, or in none, means the evidence table and the assembly are from
different runs and every arm built on them would be mislabelled.

Usage:
  python3 -I experiments/contig_pile_names.py --seed 1 \\
      --evidence results/prod_SRR34217566/run_s1/removal_evidence.tsv \\
      --contigs results/prod_SRR34217566/sample_contigs.fa.gz \\
      --tier identified_norrna --min-nt 1000 --out work/arms/identified_norrna.jsonl
"""
from __future__ import annotations

import argparse
import csv
import gzip
import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))

import loud

ROOT = Path(__file__).resolve().parents[1]
TIERS = ("identified_norrna", "rrna", "unidentified")


def contig_lengths(path: Path) -> dict[str, int]:
    opener = gzip.open if str(path).endswith(".gz") else open
    lens: dict[str, int] = {}
    name = None
    with opener(path, "rt") as h:
        for line in h:
            if line.startswith(">"):
                name = line[1:].strip()
                lens[name] = 0
            else:
                lens[name] += len(line.strip())
    return lens


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--seed", type=int, default=1, help="unused; the convention requires it")
    ap.add_argument("--evidence", type=Path, required=True)
    ap.add_argument("--contigs", type=Path, required=True)
    ap.add_argument("--tier", choices=TIERS, required=True)
    ap.add_argument("--min-nt", type=int, default=0,
                    help="a length floor, which is an operating point: state it wherever "
                         "a number derived from these names is reported")
    ap.add_argument("--out", type=Path, required=True)
    ap.add_argument("--preflight", action="store_true")
    args = ap.parse_args()

    pre = loud.Preflight("contig_pile_names.py")
    pre.file(args.evidence, "removal evidence table")
    pre.file(args.contigs, "assembly")
    pre.done(args.preflight)

    lens = contig_lengths(args.contigs)
    tier: dict[str, str] = {}
    for row in csv.DictReader(open(args.evidence), delimiter="\t"):
        c, t = row["contig"], row["tier"]
        if c in tier and tier[c] != t:
            raise SystemExit(f"{c} is in two tiers ({tier[c]}, {t}): the evidence table "
                             f"does not partition the assembly")
        tier[c] = t
    unknown = [c for c in tier if c not in lens]
    if unknown:
        raise SystemExit(f"{len(unknown)} contigs in the evidence table are not in "
                         f"{args.contigs}: different runs")

    names = [c for c, n in lens.items()
             if (tier.get(c, "unidentified") == args.tier) and n >= args.min_nt]
    args.out.parent.mkdir(parents=True, exist_ok=True)
    with open(args.out, "w") as h:
        for c in names:
            h.write(json.dumps({
                "contig": c, "length": lens[c], "tier": args.tier,
                "source": str(args.evidence),
                "note": ("tier membership from the run's own removal evidence; a contig "
                         "absent from that table was removed by no route and is the "
                         "unidentified pile"),
            }) + "\n")
    counts = {t: sum(1 for c in lens if tier.get(c, "unidentified") == t) for t in TIERS}
    print(f"{args.tier}: {len(names)} contigs at >= {args.min_nt} nt "
          f"(whole assembly {len(lens)}, tiers {counts})")


if __name__ == "__main__":
    main()
