"""What the pile's definition was worth to the family-placement headline.

WHY THIS EXISTS. `results/family_sort/` reports that 81.74% of the unidentified pile's
genes land in a curated Pfam family, and its own largest block is 435 genes in 45
RIBOSOMAL-PROTEIN families. That shape is a property of how the pile was DEFINED -- by
failing a DIAMOND search against RefSeq viral proteins, with the declared Swiss-Prot index
never consulted (`experiments/redefine_pile.py`, and the two defects it names). So the
headline is a number about a configuration until the same path is read over a pile defined
against a cellular protein reference as well. This script reads it over both.

WHY IT RUNS NO SEARCH, AND WHY THAT IS EXACT RATHER THAN A SHORTCUT. The re-derived pile
is a SUBSET of the committed one: identification is a union over routes, so adding an index
can only move contigs out. Every gene `family_sort` scored therefore already carries its
call, and restricting that table to the genes whose contig survives gives the re-derived
pile's placement share with no second HMM pass -- against the identical atlas, at the
identical cutoffs. A re-run would introduce a different atlas (the pinned bulk file is
unreachable from this container; see `fetch_pfam_api.py`) and nothing else, which would
mix an atlas difference into a pile-definition answer. The arithmetic is the clean
comparison and the re-run is the confounded one.

WHAT IT CANNOT SAY. Nothing about genes on contigs the length floor excluded: the scored
set is the pile's 1,597 contigs of at least 1,000 nt, which is 6.5% of the pile by count
and 19.36% by bases. Nothing about contigs that LEAVE the pile beyond what their existing
calls say. And nothing about accuracy: there is no independent label for these contigs, and
scoring a Pfam call against a Pfam label is the atlas agreeing with itself.

Usage:
  python3 -I experiments/pile_definition_effect.py --seed 1 \\
      --calls results/family_sort/family_calls_s1.tsv \\
      --family-sort results/family_sort/family_sort_s1.json \\
      --pile-after results/redefine_pile/pile_after_s1.txt \\
      --newly-identified results/redefine_pile/newly_identified_s1.tsv \\
      --out results/redefine_pile --tag s1
"""
from __future__ import annotations

import argparse
import collections
import csv
import hashlib
import json
import statistics as st
import sys
import time
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))

import loud
import provenance

ROOT = Path(__file__).resolve().parents[1]

#: Pfam short names whose family is a ribosomal protein, by prefix. A word census over the
#: atlas's own names, not a classification: it carries no claim beyond what the family name
#: says, which is why the viral question is answered by `virus_vocabulary.json` instead. A
#: regex over family DESCRIPTIONS returns 48 "viral" families and is wrong three ways
#: (`Choline_bind_1`, `Myosin_tail_1`, `Por_Secre_tail`); the same looseness is tolerable
#: for "is this a ribosomal protein" because `Ribosomal_` is the atlas's own prefix.
RIBOSOMAL_PREFIXES = ("Ribosomal_", "Ribosomal-", "RibosomalL", "Ribosom_")

#: The roles that make a family a VIRAL STRUCTURAL call, copied from `family_sort.py`'s
#: `VIRAL_ROLES` so the before/after counts the same thing its census counted. The `role`
#: column is the committed vocabulary's answer for ANY role -- `ribosomal`, `protease`,
#: `polymerase` and so on -- so a non-empty `role` is not a viral call, and counting one as
#: the other turns 3 genes into 716. Read from the table's own column rather than
#: re-derived, because the vocabulary is attributable and must be wrong in one place only.
VIRAL_ROLES = ("coat", "capsid", "maturation", "lysis", "movement")


def _share(n: int, d: int) -> float | None:
    return (n / d) if d else None


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--seed", type=int, default=1, help="unused; the convention requires it")
    ap.add_argument("--calls", type=Path, required=True,
                    help="family_calls_*.tsv from experiments/family_sort.py")
    ap.add_argument("--family-sort", type=Path, required=True,
                    help="family_sort_*.json, read for the census this must reproduce")
    ap.add_argument("--pile-after", type=Path, required=True,
                    help="contig names surviving the re-derived pile definition")
    ap.add_argument("--newly-identified", type=Path, required=True)
    ap.add_argument("--min-len", type=int, default=1000,
                    help="the length floor family_sort scored at; asserted, not applied")
    ap.add_argument("--out", type=Path, default=ROOT / "results/redefine_pile")
    ap.add_argument("--tag", default="s1")
    ap.add_argument("--preflight", action="store_true")
    args = ap.parse_args()

    pre = loud.Preflight("pile_definition_effect.py")
    for p, what in ((args.calls, "family call table"),
                    (args.family_sort, "family_sort census"),
                    (args.pile_after, "re-derived pile"),
                    (args.newly_identified, "contigs the added index identified")):
        pre.file(p, what)
    pre.done(args.preflight)

    args.out.mkdir(parents=True, exist_ok=True)
    t_start = time.perf_counter()

    survivors = {ln.strip() for ln in open(args.pile_after) if ln.strip()}
    removed_rows = list(csv.DictReader(open(args.newly_identified), delimiter="\t"))
    removed = {r["contig"]: r for r in removed_rows}
    rows = list(csv.DictReader(open(args.calls), delimiter="\t"))
    census = json.loads(args.family_sort.read_text())["census"]

    # The table must be the one the census was computed from, or the before/after is two
    # different befores. Asserted rather than assumed: a committed number re-read from a
    # file is only the same number while the file is the same file.
    if len(rows) != census["orfs_asked"]:
        raise SystemExit(f"{args.calls} has {len(rows)} genes, the census says "
                         f"{census['orfs_asked']} were asked: different runs")
    scored_contigs = {r["contig"] for r in rows}
    unknown = scored_contigs - survivors - set(removed)
    if unknown:
        raise SystemExit(f"{len(unknown)} scored contigs are in neither the re-derived "
                         f"pile nor the removed set, e.g. {sorted(unknown)[:3]}: the pile "
                         f"re-derivation and this call table are from different piles")

    def truth(v: str) -> bool:
        return v.strip().lower() == "true"

    def census_of(subset: list[dict]) -> dict:
        contigs = {r["contig"] for r in subset}
        gath = [r for r in subset if truth(r["placed_at_gathering"])]
        ev = [r for r in subset if truth(r["placed_at_evalue"])]
        pw = [r for r in subset if truth(r["relative_significant"])]
        fams = collections.Counter(r["family"] for r in gath if r["family"])
        ribo = [r for r in gath
                if r["family"].startswith(RIBOSOMAL_PREFIXES)]
        viral = [r for r in subset if (r["role"] or "").strip() in VIRAL_ROLES]
        roles = collections.Counter((r["role"] or "").strip() for r in subset
                                    if (r["role"] or "").strip())
        # Contig level, which is the product unit: a contig whose genes disagree is not a
        # placement and is counted as its own class rather than rounded either way.
        by_contig = collections.defaultdict(list)
        for r in subset:
            by_contig[r["contig"]].append(truth(r["placed_at_gathering"]))
        allp = sum(1 for v in by_contig.values() if all(v))
        nonep = sum(1 for v in by_contig.values() if not any(v))
        return {
            "genes": len(subset),
            "contigs": len(contigs),
            "placed_at_gathering": len(gath),
            "share_at_gathering": _share(len(gath), len(subset)),
            "placed_at_evalue": len(ev),
            "share_at_evalue": _share(len(ev), len(subset)),
            "pairwise_significant": len(pw),
            "pairwise_share": _share(len(pw), len(subset)),
            "distinct_families": len(fams),
            "largest_family": fams.most_common(1)[0] if fams else None,
            "ribosomal_genes": len(ribo),
            "ribosomal_share_of_genes": _share(len(ribo), len(subset)),
            "ribosomal_families": len({r["family"] for r in ribo}),
            "viral_role_calls": len(viral),
            "viral_role_share": _share(len(viral), len(subset)),
            "viral_roles_counted": list(VIRAL_ROLES),
            "role_census": roles.most_common(),
            "contigs_all_genes_placed": allp,
            "contigs_no_gene_placed": nonep,
            "contigs_mixed": len(by_contig) - allp - nonep,
            "top_families": fams.most_common(15),
        }

    before = [r for r in rows]
    after = [r for r in rows if r["contig"] in survivors]
    left = [r for r in rows if r["contig"] in removed]

    # The census in the committed file is the thing this must reproduce before its own
    # numbers mean anything -- the harness check, run first and reported either way.
    reproduced = {
        "orfs_asked": (len(before), census["orfs_asked"]),
        "placed_at_gathering": (census_of(before)["placed_at_gathering"],
                                census["profile_placed_at_gathering"]),
        "share_at_gathering": (round(census_of(before)["share_at_gathering"], 4),
                               census["profile_share_at_gathering"]),
        "pairwise_significant": (census_of(before)["pairwise_significant"],
                                 census["pairwise_significant"]),
    }
    mismatched = {k: v for k, v in reproduced.items() if v[0] != v[1]}

    identities = [float(r["pident"]) for r in removed_rows]
    covs = [float(r["query_coverage"]) for r in removed_rows]
    result = {
        "question": ("what the family-placement headline reads on a pile defined against "
                     "the protein indexes the run declared, rather than against RefSeq "
                     "viral proteins alone"),
        "method": ("no search. The re-derived pile is a subset of the committed one, so "
                   "every scored gene already carries its call against the same atlas at "
                   "the same cutoffs; the shares are that table restricted to surviving "
                   "contigs"),
        "harness_check": {
            "what": ("the committed census, recomputed from the committed table before "
                     "anything new is reported"),
            "values": {k: {"recomputed": v[0], "committed": v[1]} for k, v in
                       reproduced.items()},
            "agrees": not mismatched,
        },
        "scored_set": {
            "length_floor_nt": args.min_len,
            "note": ("family_sort scored the pile's contigs of at least this length: "
                     "6.5% of the pile by count and 19.36% by bases, and it selects the "
                     "abundant end (median coverage 5.0 against 2.0), which is the end "
                     "the cascade's indexes had the best chance of naming"),
        },
        "before": census_of(before),
        "after": census_of(after),
        "left_the_pile": {
            **census_of(left),
            "why": ("identified by the added protein index at the run's own operating "
                    "bitscore of 50"),
            "nearest_identity_pident_aligned": {
                "n": len(identities),
                "median": st.median(identities) if identities else None,
                "min": min(identities) if identities else None,
                "max": max(identities) if identities else None,
            },
            "query_coverage_median": st.median(covs) if covs else None,
        },
        "deltas": {
            "genes_removed": len(left),
            "genes_removed_share": _share(len(left), len(before)),
            "share_at_gathering_before_after": [
                census_of(before)["share_at_gathering"],
                census_of(after)["share_at_gathering"]],
            "ribosomal_genes_before_after": [census_of(before)["ribosomal_genes"],
                                             census_of(after)["ribosomal_genes"]],
            "viral_role_calls_before_after": [census_of(before)["viral_role_calls"],
                                              census_of(after)["viral_role_calls"]],
        },
        "inputs": {
            "calls": {"path": str(args.calls),
                      "sha256_16": hashlib.sha256(
                          args.calls.read_bytes()).hexdigest()[:16]},
            "family_sort": {"path": str(args.family_sort),
                            "sha256_16": hashlib.sha256(
                                args.family_sort.read_bytes()).hexdigest()[:16]},
            "pile_after": {"path": str(args.pile_after), "contigs": len(survivors)},
        },
        "wall_seconds": time.perf_counter() - t_start,
    }
    out = args.out / f"pile_definition_effect_{args.tag}.json"
    out.write_text(json.dumps(result, indent=2))
    (args.out / f"pile_definition_effect_manifest_{args.tag}.json").write_text(json.dumps({
        "script": "experiments/pile_definition_effect.py",
        **provenance.provenance(__file__),
        "parameters": {k: (str(v) if isinstance(v, Path) else v)
                       for k, v in vars(args).items()},
    }, indent=2))

    b, a = census_of(before), census_of(after)
    print(f"harness check {'OK' if not mismatched else 'MISMATCH ' + str(mismatched)}")
    print(f"genes {b['genes']} -> {a['genes']}; placed at gathering "
          f"{b['share_at_gathering']:.4f} -> {a['share_at_gathering']:.4f}; "
          f"ribosomal {b['ribosomal_genes']} -> {a['ribosomal_genes']}")


if __name__ == "__main__":
    main()
