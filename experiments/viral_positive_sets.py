#!/usr/bin/env python3
"""Positive control sets of real viral contigs from this water, at this sample's lengths.

WHY THESE EXIST. `experiments/false_call_cut.json` declares, before anything was run, that
the divergence ladder CANNOT validate a length-dependent arm: every ladder sequence is a
whole published genome of 1,027 to 97,065 nt carrying many genes, so "require a second viral
gene" is nearly free there by construction, while the sequence this tool is pointed at is a
634 nt contig carrying one. An arm that reads no sensitivity cost on the ladder and deletes a
class of real short-contig discovery has measured the panel, not the rule.

So the arms need a positive set made of real contigs at real lengths. Three are built, and
reporting all three is the point rather than a hedge, because each is wrong in a different
direction:

  kraken2_viral                 contigs Kraken2 placed UNDER Viruses (10239). Two
                                instruments agreeing, and the only set here whose membership
                                does not involve the protein route at all. It is also tiny -
                                Kraken2 at confidence 0.1 is severely conservative on contigs
                                (results/public_health_view/ measured its viral calls
                                collapsing from 1,021 to 11) - so it is a hard set with no
                                statistical power, and a rate over it is quoted as a count.

  near_reference_viral          contigs whose best viral protein hit is at or above the 97%
                                identity of reference_classes.json's top band. Many more of
                                them, and CONTAMINATED IN EXACTLY THE WAY THIS EXPERIMENT IS
                                ABOUT: a contig matching "LSU ribosomal protein L19p
                                [Escherichia phage vB_EcoM-613R3]" at 99% identity is far
                                more likely to be the host's ribosomal protein than the
                                phage's. Reported, with that sentence, and never alone.

  near_reference_viral_clean    the same set minus every contig a NUCLEOTIDE route placed
                                outside Viruses - SILVA calling it ribosomal, or Kraken2
                                naming a non-viral taxon. The exclusion is by a route
                                independent of the protein contest under test, which is the
                                mirror of how viral_call_arms.py defines the background arms
                                and the reason neither membership test contains the thing
                                being measured.

NONE OF THEM IS GROUND TRUTH, and the directions are opposite: the first is too small, the
second is inflated by host genes sitting in viral records, and the third removes some genuine
viral contigs along with them because Kraken2 is conservative. An arm's retention is read
across all three.
"""
from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))

import region_contest as rc
import viral_call_arms as vca

NEAR_REFERENCE_PERCENT = 97.0
"""reference_classes.json's `reference or near-reference` band floor, imported as a value
rather than re-chosen: a positive set defined at a threshold picked for this experiment would
be a threshold picked after seeing the survivors."""


def build(viral_hits: Path, nodes_dmp: Path, evidence: Path, *,
          operating_bitscore: float) -> tuple[dict, dict]:
    viral = rc.read_hsps(viral_hits)
    with_hit = {n for n, hs in viral.items()
                if max(h["bits"] for h in hs) >= operating_bitscore}
    near = {n for n in with_hit
            if max(viral[n], key=lambda h: h["bits"])["pident"] >= NEAR_REFERENCE_PERCENT}
    arms, taxids = vca.background_arms(evidence)
    viral_tax = vca.viral_taxids(nodes_dmp)
    k2_viral = {c for c, t in taxids.items() if t in viral_tax}
    named_non_virally = ((set(arms["background_taxonomic"]) - k2_viral)
                         | set(arms["background_rrna"]))
    sets = {
        "kraken2_viral": sorted(k2_viral & with_hit),
        "near_reference_viral": sorted(near),
        "near_reference_viral_clean": sorted(near - named_non_virally),
    }
    census = {
        "near_reference_percent": NEAR_REFERENCE_PERCENT,
        "operating_bitscore": operating_bitscore,
        "contigs_with_a_viral_hit_at_the_operating_point": len(with_hit),
        "kraken2_placed_under_viruses": len(k2_viral),
        "near_reference_excluded_as_named_non_virally":
            len(near & named_non_virally),
        "sizes": {k: len(v) for k, v in sets.items()},
        "what_none_of_them_is": (
            "ground truth. The first is too small to carry a rate, the second is inflated by "
            "host genes sitting inside viral records, and the third removes some genuine "
            "viral contigs along with them because Kraken2 at confidence 0.1 is conservative "
            "on contigs. An arm's retention is read across all three."),
    }
    return sets, census


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--viral-hits", type=Path, required=True)
    ap.add_argument("--nodes-dmp", type=Path, required=True)
    ap.add_argument("--evidence", type=Path, default=vca.EVIDENCE)
    ap.add_argument("--library-fasta", type=Path, required=True)
    ap.add_argument("--operating-bitscore", type=float, default=50.0)
    ap.add_argument("--out", type=Path, required=True, help="the arms directory")
    ap.add_argument("--census", type=Path, required=True)
    args = ap.parse_args()

    sets, census = build(args.viral_hits, args.nodes_dmp, args.evidence,
                         operating_bitscore=args.operating_bitscore)
    seqs: dict[str, list[str]] = {}
    nm = None
    for line in args.library_fasta.open():
        if line.startswith(">"):
            nm = line[1:].split()[0]
            seqs[nm] = []
        elif nm is not None:
            seqs[nm].append(line.strip())
    for label, members in sets.items():
        (args.out / f"members_{label}.txt").write_text("\n".join(members) + "\n")
        with (args.out / f"{label}.fa").open("w") as h:
            for m in members:
                h.write(f">{m}\n{''.join(seqs[m])}\n")
        lens = sorted(len("".join(seqs[m])) for m in members)
        census.setdefault("lengths", {})[label] = {
            "contigs": len(lens),
            "median_nt": lens[len(lens) // 2] if lens else None,
            "under_1500_nt": sum(1 for x in lens if x < 1500),
        }
    args.census.write_text(json.dumps(census, indent=2, sort_keys=True) + "\n")
    print(json.dumps(census, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
