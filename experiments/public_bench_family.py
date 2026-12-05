#!/usr/bin/env python3
"""A family-held-out index: every protein of every family the query set belongs to, removed.

WHY THIS IS A DIFFERENT QUESTION FROM THE TIME SPLIT. A time split asks whether the index
contains the query. It does not ask whether the index contains the query's *family*, and
for a homology search that is the question that matters: `results/opensource_bench/`'s own
held-out-index arm barely moved when 147 of 157 panel proteins were dropped, and said so -
*"that column is homology to surviving relatives, not memorisation"*. A relative one species
away is almost as good as the record itself. So the strongest leak-free positive arm
available here is not the newest records, it is records whose whole ICTV family is absent
from the index.

WHAT IS REMOVED. Every protein in the release catalogue whose taxid sits under one of the
query set's families, for all 76 of them at once rather than one family at a time. One
index instead of 76 is a deliberate trade and it has a cost worth stating: a query from
family A is also being denied family B, so the arm is harder than a per-family leave-one-out
would be, and the number it produces is a LOWER bound on per-family retention. The reason to
take that trade is that 76 indexes is 76 DIAMOND databases and the same number of searches,
and a lower bound that exists beats a tight bound that does not.

WHAT IS NOT REMOVED. Anything above family: the order, class and phylum stay, so this is
"no member of this family is in the database", not "nothing related is". The honest version
of the claim, in the same words `opensource_bench_protein_tier.py` uses about its own
congener problem.

AND THE ASYMMETRY AGAIN. geNomad's marker profiles, VirSorter2's classifiers and Jaeger's
weights all still know these families and cannot be made to forget them. This arm therefore
handicaps hapax alone, which is the direction that makes a hapax win meaningful and a hapax
loss uninterpretable. Stated on every table it appears in.
"""
from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))

import provenance
import public_bench_labels as labels_mod
import public_bench_sets as sets


def descendants(parent: dict[str, str], roots: set[str]) -> set[str]:
    """Every taxid under any of `roots`, by one upward walk per taxid.

    Upward rather than downward because `nodes.dmp` is a child->parent mapping and
    inverting it for three million nodes to answer a membership question is a cache the
    walk does not need. Each walk stops at a root, at the tree's top, or on a cycle - a
    malformed dump must not hang a run that would then look like a slow search.
    """
    out, memo = set(), {}

    def under(tx: str) -> bool:
        seen, chain = set(), []
        cur = tx
        while cur and cur not in seen and cur != "1":
            if cur in memo:
                hit = memo[cur]
                break
            if cur in roots:
                hit = True
                break
            seen.add(cur)
            chain.append(cur)
            cur = parent.get(cur)
        else:
            hit = False
        for c in chain:
            memo[c] = hit
        return hit

    for tx in parent:
        if under(tx):
            out.add(tx)
    return out


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--sets", type=Path, required=True)
    ap.add_argument("--labels", type=Path, required=True,
                    help="public_bench_labels.py --out, for query_labels.json")
    ap.add_argument("--catalog", type=Path, required=True,
                    help="the filtered release catalogue of the index being truncated")
    ap.add_argument("--index-fasta", type=Path, required=True)
    ap.add_argument("--nodes-dmp", type=Path, required=True)
    ap.add_argument("--names-dmp", type=Path, required=True)
    ap.add_argument("--out", type=Path, required=True)
    ap.add_argument("--seed", type=int, default=1)
    args = ap.parse_args()

    args.out.mkdir(parents=True, exist_ok=True)
    query_labels = json.loads((args.labels / "query_labels.json").read_text())
    families = sorted({v["family"] for v in query_labels.values() if v["family"]})
    if not families:
        raise SystemExit("the query set resolved to no families, so there is nothing to "
                         "hold out and this arm would be the untruncated index")

    parent, rank = labels_mod.read_nodes(args.nodes_dmp)
    # family NAME -> taxid, from the dump rather than from a hand-written table.
    fam_taxids, wanted = set(), {t for t, r in rank.items() if r == "family"}
    names = labels_mod.read_names(args.names_dmp, wanted)
    by_name = {}
    for tx, nm in names.items():
        by_name[nm] = tx
    missing = [f for f in families if f not in by_name]
    for f in families:
        if f in by_name:
            fam_taxids.add(by_name[f])
    if not fam_taxids:
        raise SystemExit("no query family resolved to a taxid in nodes.dmp/names.dmp")

    under = descendants(parent, fam_taxids)
    # The catalogue carries a taxid per PROTEIN accession, so the removal is decided from
    # the same file the time split is decided from, and the two truncations are therefore
    # commensurable rather than being built by two different routes.
    genomic, protein, _ = sets.read_catalog(args.catalog)
    keep, drop_accs = set(), set()
    with args.catalog.open() as fh:
        for line in fh:
            parts = line.rstrip("\n").split("\t")
            acc = parts[0].rsplit(".", 1)[0]
            if not acc.startswith(sets.PROTEIN_PREFIXES):
                continue
            tx = parts[1] if len(parts) > 1 else ""
            if tx in under:
                drop_accs.add(acc)
            else:
                keep.add(acc)
    if not drop_accs:
        raise SystemExit(
            "no protein in the catalogue sits under a query family, so this index is the "
            "untruncated one wearing a family-held-out label. Either the taxid column or "
            "the family resolution is wrong, and the arm would read as a clean result.")

    out_fa = args.out / "index_family_heldout.faa"
    stats = sets.truncate_index(args.index_fasta, keep, out_fa)
    manifest = {
        "seed": args.seed,
        "catalog": str(args.catalog),
        "query_families": len(families),
        "families_resolved_to_a_taxid": len(fam_taxids),
        "families_not_in_the_dump": missing,
        "taxids_under_those_families": len(under),
        "protein_accessions_dropped": len(drop_accs),
        "protein_accessions_kept": len(keep),
        "index": stats,
        "what_is_not_removed": "anything above family. The order, class and phylum stay, "
                               "so this is 'no member of this family is in the database', "
                               "not 'nothing related is'.",
        "why_one_index_and_not_76": "76 leave-one-out indexes is 76 DIAMOND databases and "
                                    "76 searches. Holding all query families out at once "
                                    "makes the arm harder than leave-one-out, so its "
                                    "retention is a LOWER bound on the per-family number.",
        "the_asymmetry": "geNomad's markers, VirSorter2's classifiers and Jaeger's weights "
                         "still know these families and cannot be made to forget them, so "
                         "this arm handicaps hapax alone.",
        "provenance": provenance.provenance(__file__),
    }
    (args.out / f"family_heldout_s{args.seed}.json").write_text(
        json.dumps(manifest, indent=2, sort_keys=True) + "\n")
    print(json.dumps({k: v for k, v in manifest.items()
                      if k not in ("provenance", "families_not_in_the_dump")}, indent=2))
    if missing:
        print(f"{len(missing)} query families are not in the taxonomy dump: "
              f"{missing[:8]}{' ...' if len(missing) > 8 else ''}")


if __name__ == "__main__":
    main()
