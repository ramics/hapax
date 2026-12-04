#!/usr/bin/env python3
"""Extract the viral subject proteins that any call names, for arm B's witness test.

WHY IT IS THE INDEX'S OWN FASTA. `experiments/false_call_cut.json`'s arm B asks whether the
viral subject a call names is itself better explained as cellular. The sequence it reasons
about has to be the sequence the call named - the record in `viral.1.protein.faa.gz` that
DIAMOND scored - and not a re-fetch of that accession from a live service, which can have
been revised since the index was built. The accession is the same and the residues need not
be, and a witness test run against different residues than the call is a comparison of two
things.

It is also a lot smaller: the arms, the panel and the holdout between them implicate a few
thousand of the 722,823 records, so the one new search this experiment needs is over those.
"""
from __future__ import annotations

import argparse
import gzip
import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))

import search_hits


class NoSubjectsImplicated(RuntimeError):
    """Raised rather than writing an empty query file.

    An empty FASTA searches cleanly, produces an empty hit table, and makes arm B read
    "removed nothing" - which is the same output as the arm working and finding no witness.
    CLAUDE.md: record "no significant hits" as an explicit census, because an empty table and
    a search that never ran look identical.
    """


def wanted(paths: list[Path], *, evalue_below: float) -> set[str]:
    out: set[str] = set()
    for p in paths:
        for row in search_hits.read_hits(p, program="diamond_blastx"):
            if float(row["evalue"]) <= evalue_below:
                out.add(row["sseqid"])
    return out


def extract(faa: Path, names: set[str], out: Path) -> dict:
    opener = gzip.open if faa.suffix == ".gz" else open
    found, write = set(), False
    with opener(faa, "rt") as src, out.open("w") as dst:
        for line in src:
            if line.startswith(">"):
                acc = line[1:].split()[0]
                write = acc in names
                if write:
                    found.add(acc)
            if write:
                dst.write(line)
    return {"implicated": len(names), "found_in_the_index": len(found),
            "named_but_absent_from_the_index": sorted(names - found)[:20],
            "named_but_absent_count": len(names - found)}


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--viral-faa", type=Path, required=True)
    ap.add_argument("--hits", action="append", type=Path, default=[], required=True)
    ap.add_argument("--out", type=Path, required=True)
    ap.add_argument("--census", type=Path, required=True)
    ap.add_argument("--significance", type=float, default=1e-5)
    args = ap.parse_args()

    names = wanted(args.hits, evalue_below=args.significance)
    if not names:
        raise NoSubjectsImplicated(
            f"no viral subject in {[str(p) for p in args.hits]} reaches E <= "
            f"{args.significance}, so arm B would be run over an empty query set and read as "
            f"removing nothing")
    census = extract(args.viral_faa, names, args.out)
    census.update({"viral_faa": str(args.viral_faa), "significance": args.significance,
                   "hit_tables": [str(p) for p in args.hits]})
    args.census.write_text(json.dumps(census, indent=2, sort_keys=True) + "\n")
    print(json.dumps(census, indent=2, sort_keys=True))
    if census["named_but_absent_count"]:
        # Not fatal, but it must be visible: a subject the index named and the FASTA does not
        # hold means the .dmnd and the FASTA are different builds, and arm B would silently
        # find no witness for exactly those calls.
        print(f"WARNING: {census['named_but_absent_count']} named subjects are not in "
              f"{args.viral_faa}; arm B cannot test those calls and they are listed in the "
              f"census", file=sys.stderr)


if __name__ == "__main__":
    main()
