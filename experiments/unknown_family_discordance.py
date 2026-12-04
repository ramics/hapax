#!/usr/bin/env python3
"""Can the two ends of an unidentified contig be shown to point at different things?

WHY THIS IS A SEPARATE, TINY SCRIPT. The chimaera test everyone reaches for first is
"the two halves hit different families, or different organisms", and this repo has run
versions of it twice: ORF-subject disagreement fires on 46.3% of divergent contigs against
39.3% of a near-reference control (`results/divergent_contigs/`), and the split-mapping
call fires on 0.04% of unidentifiable contigs against 0.15% of identified ones, the wrong
way round (`results/partial_alignment/`). Both are flags whose controls move with them.

Before measuring it a third time on a new pile, the thing to establish is whether the test
is ANSWERABLE there, and that is arithmetic on committed tables rather than a search. A
discordance test needs two ends that each point somewhere. On a pile whose defining
property is that nothing points anywhere, most contigs cannot supply that, and a rate
computed over the few that can is a rate about the most recognisable corner of the pile.

So this script writes the eligibility census and the discordance rate on the rows where the
test can run, with the rate on the pile contigs that DID get a call as the comparator -
"no significant hits" recorded as an explicit census rather than an empty table
(CLAUDE.md). It re-reads `results/family_floor/family_calls_s1.tsv` and nothing else; no
search runs, so the seed drives nothing and is recorded only so the manifest has one.
"""
from __future__ import annotations

import argparse
import collections
import csv
import json
import re
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))

import provenance

ORGANISM = re.compile(r"\[([^\]]+)\]\s*$")


def organism(title: str) -> str | None:
    """The bracketed organism RefSeq puts at the end of a defline, or None.

    Genus only, because two proteins of the same virus deposited from different isolates
    carry different strain suffixes and a strain difference is not a taxon disagreement.
    """
    m = ORGANISM.search(title or "")
    if not m:
        return None
    return m.group(1).split()[0]


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--calls", type=Path, required=True)
    ap.add_argument("--pile", type=Path, required=True)
    ap.add_argument("--seed", type=int, required=True)
    ap.add_argument("--out", type=Path, required=True)
    args = ap.parse_args()

    rows = list(csv.DictReader(open(args.calls), delimiter="\t"))
    pile = [l.strip() for l in open(args.pile) if l.strip()]
    calibrated = {r["contig"] for r in rows if r["placed_band_calibrated"] == "True"}
    unknown = {n for n in pile if n not in calibrated}

    by_contig = collections.defaultdict(list)
    for r in rows:
        by_contig[r["contig"]].append(r)

    def arm(names: set[str], label: str) -> dict:
        genes = sum(len(by_contig.get(n, [])) for n in names)
        multi = [n for n in names if len(by_contig.get(n, [])) >= 2]
        # a gene "points somewhere" if either arm of the family sort gave it anything at
        # all, even below the calibrated bar: this is the eligibility question, so the
        # loosest reading of pointing is the right one here.
        def points(r):
            return (r["family_accession"] or "") != "" or (r["relative"] or "") != ""

        eligible, fam_disc, tax_disc = [], [], []
        for n in multi:
            gs = [r for r in by_contig[n] if points(r)]
            if len(gs) < 2:
                continue
            eligible.append(n)
            fams = {r["family_accession"] for r in gs if r["family_accession"]}
            orgs = {organism(r["relative_title"]) for r in gs if r["relative_title"]}
            orgs.discard(None)
            if len(fams) >= 2:
                fam_disc.append(n)
            if len(orgs) >= 2:
                tax_disc.append(n)
        return {
            "arm": label,
            "contigs": len(names),
            "contigs_with_a_gene_asked": sum(1 for n in names if n in by_contig),
            "genes_asked": genes,
            "contigs_with_two_or_more_genes": len(multi),
            "contigs_where_two_genes_point_anywhere": len(eligible),
            "eligible_share_of_arm": round(len(eligible) / len(names), 4) if names else None,
            "family_discordant": len(fam_disc),
            "family_discordant_rate_among_eligible":
                round(len(fam_disc) / len(eligible), 4) if eligible else None,
            "taxon_discordant": len(tax_disc),
            "taxon_discordant_rate_among_eligible":
                round(len(tax_disc) / len(eligible), 4) if eligible else None,
            "examples": sorted(fam_disc)[:10],
        }

    manifest = {
        "what": "whether a halves-disagree chimaera test is answerable on the "
                "unidentified pile, and its rate where it is",
        "scores_novelty": False,
        "seed": args.seed,
        "seed_drives": "nothing; no search and no shuffle runs here",
        "provenance": provenance.provenance(__file__),
        "inputs": {"calls": provenance.rel(args.calls), "pile": provenance.rel(args.pile)},
        "unknown_pile": arm(unknown, "no calibrated family call"),
        "called_pile_comparator": arm(calibrated, "a calibrated family call"),
        "prior_art": {
            "results/divergent_contigs/": "ORF-subject disagreement fires on 46.3% of the "
                                          "divergent arm against 39.3% of a near-reference "
                                          "control, so the flag describes how the "
                                          "assembler joins genes rather than divergence",
            "results/partial_alignment/": "the split-mapping chimaera call fires on 0.04% "
                                          "of unidentifiable against 0.15% of identified "
                                          "contigs, the wrong way round",
        },
        "bias": "both discordance readings are computed only where two genes of one contig "
                "each point somewhere, which selects the most recognisable contigs in each "
                "arm; the rate is therefore not a rate about the arm, and the eligibility "
                "share is the number to read first",
    }
    args.out.parent.mkdir(parents=True, exist_ok=True)
    args.out.write_text(json.dumps(manifest, indent=2) + "\n")
    print(json.dumps({k: manifest[k] for k in
                      ("unknown_pile", "called_pile_comparator")}, indent=2))


if __name__ == "__main__":
    main()
