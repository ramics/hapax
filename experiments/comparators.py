#!/usr/bin/env python3
"""The cellular comparators the region contest may be run against, built in one place.

WHY THIS MODULE EXISTS. `experiments/public_bench_contest.py` and
`experiments/region_contest.py` each build the shipped comparator the same way: Swiss-Prot
with every entry whose *description* names a virus, phage, viridae or viroid removed. That
filter is a name test and `results/false_call_cut/` records its own known cost in writing -
"a prophage protein annotated as a bacterial gene stays in", and the reverse, which is the
part that had never been measured: a **cellular** protein whose description mentions a
phage is removed from the cellular comparator.

Measured here on Swiss-Prot 2026_05, by NCBI taxonomy lineage against the OX= taxid every
entry's header carries:

  * 588 entries are removed by the name filter and are **not** viral by taxonomy - abortive
    phage resistance proteins, anti-bacteriophage proteins, SPbeta prophage-derived
    *Bacillus* proteins, and eukaryotic proteins whose names mention a virus
    (BCL2/adenovirus E1B-interacting protein). Every one of them is a cellular protein the
    contest is forbidden to use as a rival.
  * 18 entries are kept by the name filter and ARE viral by taxonomy - intracisternal
    A-particle Gag/Pol, mosquito cell fusing agent polyprotein, alphasatellite Para-Reps.
    Viral sequence sitting inside the "cellular" comparator, which can refuse a real call.

So the name filter is wrong in both directions at once, and the taxonomy filter is not a
wider comparator: it is the SAME release, with the viral/cellular boundary drawn by the
taxonomy that owns the question rather than by four words. SPEC §11.25 killed *widening*
the comparator (UniRef50, 60x, costing ~10 points of retention per point of false-call
rate); this changes neither its release nor its size by more than a thousandth.

BOTH BUILDERS RAISE WHERE THEIR FILTER REMOVES NOTHING. A comparator that is Swiss-Prot as
shipped is 3.14% viral by entry, and a contest run against it on viral sequence is virus
against virus decided by whichever index holds the nearer relative.
"""
from __future__ import annotations

import argparse
import gzip
import json
import re
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))

import provenance

#: What Swiss-Prot CALLS viral: the filter `public_bench_contest.py` and
#: `region_contest.py` ship, restated here only so the two builders can be compared in one
#: run. It is imported from here by the plasmid experiment rather than re-typed.
VIRAL_NAMES = ("virus", "phage", "viridae", "viroid")

#: NCBI taxonomy id of Viruses. The root the lineage walk looks for.
VIRUSES = 10239

OX = re.compile(r" OX=(\d+)")


def parents(nodes_dmp: Path) -> dict[int, int]:
    """taxid -> parent taxid, from nodes.dmp. 2.4M rows, ~150 MB resident."""
    out: dict[int, int] = {}
    with nodes_dmp.open() as fh:
        for line in fh:
            parts = line.split("\t|\t")
            out[int(parts[0])] = int(parts[1])
    if not out:
        raise SystemExit(f"{nodes_dmp} parsed to no rows; the lineage test would answer "
                         f"'not viral' for every entry and the filter would remove nothing")
    return out


def under_viruses(taxid: int, par: dict[int, int], *, root: int = VIRUSES) -> bool:
    seen = 0
    t = taxid
    while t and t != 1 and seen < 200:
        if t == root:
            return True
        nxt = par.get(t)
        if nxt is None or nxt == t:
            return False
        t = nxt
        seen += 1
    return False


def build(sprot_gz: Path, out_fa: Path, *, how: str,
          nodes_dmp: Path | None = None) -> dict:
    """Write the non-viral half of Swiss-Prot by `how`, and census what moved.

    `how` is "name" (the shipped filter) or "taxonomy" (lineage under 10239). The census
    counts the two disagreement classes, because the whole point of running both is which
    entries they differ on.
    """
    if how not in ("name", "taxonomy"):
        raise SystemExit(f"unknown comparator filter {how!r}")
    if how == "taxonomy" and nodes_dmp is None:
        raise SystemExit("--nodes-dmp is required for the taxonomy filter; without it "
                         "every entry would read as cellular")
    par = parents(nodes_dmp) if how == "taxonomy" else {}
    cache: dict[int, bool] = {}
    kept = dropped = no_ox = 0
    disagree_name_viral_tax_cellular = disagree_name_cellular_tax_viral = 0
    with gzip.open(sprot_gz, "rt") as fh, out_fa.open("w") as out:
        write = False
        for line in fh:
            if line.startswith(">"):
                by_name = any(n in line.lower() for n in VIRAL_NAMES)
                m = OX.search(line)
                if m is None:
                    no_ox += 1
                    by_tax = by_name          # nothing to test; the name test stands in
                else:
                    tx = int(m.group(1))
                    if tx not in cache:
                        cache[tx] = under_viruses(tx, par) if par else False
                    by_tax = cache[tx]
                if par:
                    if by_name and not by_tax:
                        disagree_name_viral_tax_cellular += 1
                    if by_tax and not by_name:
                        disagree_name_cellular_tax_viral += 1
                viral = by_name if how == "name" else by_tax
                write = not viral
                kept += write
                dropped += not write
            if write:
                out.write(line)
    if dropped == 0:
        raise SystemExit(
            f"{sprot_gz}: the {how} filter removed nothing, so this comparator is "
            f"Swiss-Prot as shipped (3.14% viral by entry) and the contest would be virus "
            f"against virus on exactly the material the rule must not reject")
    census = {"filter": how, "kept": kept, "dropped": dropped,
              "headers_without_OX": no_ox,
              "what_this_is_not": "a claim that the remainder contains no viral protein",
              "source": str(sprot_gz), "fasta": str(out_fa)}
    if par:
        census["disagreements_with_the_name_filter"] = {
            "name_calls_viral_taxonomy_calls_cellular":
                disagree_name_viral_tax_cellular,
            "name_calls_cellular_taxonomy_calls_viral":
                disagree_name_cellular_tax_viral}
    return census


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--sprot-gz", type=Path, required=True)
    ap.add_argument("--out", type=Path, required=True)
    ap.add_argument("--how", choices=("name", "taxonomy"), required=True)
    ap.add_argument("--nodes-dmp", type=Path, default=None)
    ap.add_argument("--census", type=Path, required=True)
    args = ap.parse_args()
    census = build(args.sprot_gz, args.out, how=args.how, nodes_dmp=args.nodes_dmp)
    census["provenance"] = provenance.provenance(__file__)
    args.census.write_text(json.dumps(census, indent=2, sort_keys=True) + "\n")
    print(json.dumps({k: v for k, v in census.items() if k != "provenance"},
                     indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
