#!/usr/bin/env python3
"""What the cascade REPORTS as viral, over the benchmark's arms, plus two real-background arms.

WHY THIS EXISTS. `results/opensource_bench/` gave the cascade's protein tier a column and
found it better on the divergence ladder than any of the three published tools. That column
measured whether the tier's search *hits* a genome. `results/holdout_cascade/` measured what
a reader of a run actually sees, and the two answers disagree completely: the withheld virus
is hit at bitscore 812 and reported nowhere, because tier 1 pooled every index into one
`identified` set and the three published tools all emit a call list where hapax emitted none.
So the benchmark's hapax column was scoring a capability the pipeline did not deliver.

This script measures the delivered output. It applies the production rule - DIAMOND blastx,
best bitscore per contig per index, called at `classify_contigs.py --operating-bitscore`,
and a call reported only where the index is declared of a viral class in
`reference_classes.json` - and reports, per arm, what the run would put in front of a reader.

THE BEFORE COLUMN IS MEASURED, NOT ASSERTED. Both halves of the old behaviour are run as
their own arms over the same hits:

  - `reported_before`: nothing. Tier 1 wrote no call list, so the count is zero by
    construction on every arm, which is the point and is recorded as an explicit census
    rather than left as an empty column.
  - `hidden_by_max_bitscore`: contigs with a viral hit at the operating point whose best
    row across all indexes came from a NON-viral index. Before this change the evidence
    table kept one row per contig by maximum bitscore over every index, so for these the
    viral evidence did not survive the script at all - the class fix alone would not have
    recovered them. This arm is why the evidence key is now (contig, index).

THE TWO NEW ARMS ARE THE CONTROL THE WHOLE BENCHMARK WAS MISSING, and the distinction is
CLAUDE.md's: a shuffled null says what a field reads on sequence carrying no information; it
is not a bias statement, and only a known-negative made of REAL sequence says what a field
reads on real input for the wrong reason. Every tool in `results/opensource_bench/` was
controlled with a dinucleotide shuffle and none with real non-viral sequence.

  - `background_rrna`: every contig SILVA identified as ribosomal, whatever else named it.
    Real sequence from the same water, definitively not a virus. ITS BIAS, STATED: rRNA is
    non-coding, which is the easy case for a protein-homology tool and the hard case for
    nothing here, so a homology tool's rate on this arm is a FLOOR on its false-call rate
    and not a general one.
  - `background_taxonomic`: every contig Kraken2 named, whatever else named it. Real,
    protein-coding, and an UPPER bound in the other direction: PlusPF-16 contains viral
    records, so a viral call on this arm can be a genuine virus the nucleotide route named
    and the protein route independently recognised. The number bounds the false-call rate
    from above and is reported as that, never as a false-call rate.

NEITHER ARM IS CONDITIONED ON THE ROUTE BEING TESTED, and the first version of both was.
Defining them as "named by SILVA/Kraken2 and by nothing else" put "has no protein hit at
this operating point" inside the membership test, and the viral route then read 0 of 9,122
and 0 of 4,055 - a control that could not fail, reading the number that flatters the thing
it controls. Measured again with membership decided by the nucleotide routes alone, the
viral route can fire on both and does. That is the same defect `cognate`'s notes record as
having been made three separate ways, every time in the direction that flattered the
thesis, and it is left written down here rather than tidied away.
"""
from __future__ import annotations

import argparse
import collections
import csv
import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))

import provenance
import reference_classes
import search_hits

ROOT = Path(__file__).resolve().parents[1]
PROD = ROOT / "results/prod_SRR34217566"
EVIDENCE = PROD / "run_s1/removal_evidence.tsv"

#: `classify_contigs.py --operating-bitscore`. The production floor, not a new one: no
#: threshold in this script was chosen after looking at where the holdout sits.
OPERATING_BITSCORE = 50.0


def best_per_index(hits_tsv: Path, index: str) -> dict[str, dict]:
    """The best row per query for one index, read through the shared parser.

    Through `search_hits` rather than a private split, because this repo has already had
    two impossible values survive in a committed table built by hand-parsed DIAMOND output
    (a coverage above 1.0 from counting gap columns, and a residues-over-nucleotides
    fraction capped at 1/3).
    """
    best: dict[str, dict] = {}
    for row in search_hits.read_hits(hits_tsv, program="diamond_blastx"):
        q = row["qseqid"]
        if q not in best or row["bitscore"] > best[q]["bitscore"]:
            qlen = row.get("qlen")
            span = abs(row["qend"] - row["qstart"]) + 1
            best[q] = {"index": index, "subject": row["sseqid"], "pident": row["pident"],
                       "aln_aa": row["length"], "evalue": row["evalue"],
                       "bitscore": row["bitscore"],
                       "query_coverage": round(span / qlen, 4) if qlen else None}
    return best


def arms_from_committed(members_dir: Path) -> dict[str, list[str]]:
    """The benchmark's own arms, read from the files `opensource_bench.py` wrote.

    Not rebuilt here. Two scripts each deriving "the residue" from the same committed
    inputs is how two arms come to differ by one contig and nothing says which.
    """
    arms = {}
    for path in sorted(members_dir.glob("members_*.txt")):
        arms[path.stem[len("members_"):]] = [l.strip() for l in path.open() if l.strip()]
    if not arms:
        raise SystemExit(f"no members_*.txt in {members_dir}; run opensource_bench.py first")
    return arms


def viral_taxids(nodes_dmp: Path) -> set[str]:
    """Every taxid under Viruses (10239), from the NCBI taxonomy's own nodes.dmp.

    WHY THIS IS NEEDED. `background_taxonomic` is every contig Kraken2 named, and the
    database it named them with is PlusPF-16, which CONTAINS viral records. So a viral
    call on that arm can be a genuine virus that the nucleotide route named and the
    protein route independently recognised, and without the taxonomy the arm yields an
    upper bound on the false-call rate and nothing more. With it, the arm splits into the
    two cells that mean different things - Kraken2 says viral and so does the protein
    route, which is agreement between two instruments, against Kraken2 says cellular and
    the protein route says viral, which is the false-call rate the arm was built for.
    `results/opensource_bench/` said nothing adjudicates between the tools' calls; this
    adjudicates one pair of them.
    """
    parent: dict[str, str] = {}
    with nodes_dmp.open() as fh:
        for line in fh:
            f = [x.strip() for x in line.split("|")]
            parent[f[0]] = f[1]
    viral, ROOT_VIRUS = set(), "10239"
    for taxid in parent:
        seen, node = [], taxid
        while node in parent and node not in ("1", ""):
            if node == ROOT_VIRUS or node in viral:
                viral.update(seen); viral.add(taxid)
                break
            seen.append(node)
            nxt = parent[node]
            if nxt == node:
                break
            node = nxt
    if ROOT_VIRUS not in viral or len(viral) < 10000:
        raise SystemExit(f"{nodes_dmp} yielded {len(viral)} viral taxids, which is not a "
                         f"taxonomy: an empty or tiny set would make every Kraken2 call "
                         f"read as cellular and the arm as a clean false-call rate")
    return viral


def background_arms(evidence: Path) -> dict[str, list[str]]:
    """The two real-background arms, from the production run's own removal evidence.

    THE DEFINITION HAS TO BE INDEPENDENT OF THE ROUTE BEING TESTED, and the first version
    of this function was not: it took contigs where SILVA was the ONLY route that named
    them, which means "no protein hit at this operating point" was part of the membership
    test. The viral route then read 0 of 9,122 and 0 of 4,055 - a control that could not
    fail, reading exactly the number that flatters the thing it was controlling. That is
    the third time this group of repos has made that mistake and it was caught here only
    by the zeroes being too clean.

    So a contig is in `background_rrna` when SILVA named it, and in
    `background_taxonomic` when Kraken2 named it, whatever else did. The protein route is
    free to fire on either, and the rate it fires at is the measurement.
    """
    routes: dict[str, set[str]] = collections.defaultdict(set)
    taxids: dict[str, str] = {}
    for row in csv.DictReader(evidence.open(), delimiter="\t"):
        routes[row["contig"]].add(row["route"])
        if row["index"]:
            reference_classes.reference_class(row["index"])
        if row["route"] == "kraken2":
            taxids[row["contig"]] = row["subject_or_taxon"]
    rrna = sorted(c for c, r in routes.items() if "rrna" in r)
    taxo = sorted(c for c, r in routes.items() if "kraken2" in r)
    if not rrna or not taxo:
        raise SystemExit(f"{evidence} yielded {len(rrna)} rRNA and {len(taxo)} Kraken2 "
                         f"contigs; an empty background arm is a control that cannot fail")
    return {"background_rrna": rrna, "background_taxonomic": taxo}, taxids


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--out", type=Path, required=True)
    ap.add_argument("--members", type=Path, required=True,
                    help="the directory opensource_bench.py wrote members_*.txt into")
    ap.add_argument("--hits", action="append", default=[], metavar="INDEX=PATH",
                    help="a DIAMOND blastx output over the whole library, per index; "
                         "repeatable. The index name must be declared in "
                         "reference_classes.json")
    ap.add_argument("--evidence", type=Path, default=EVIDENCE,
                    help="the production run's removal_evidence.tsv, for the background "
                         "arms")
    ap.add_argument("--nodes-dmp", type=Path, default=None,
                    help="NCBI taxonomy nodes.dmp, to split the Kraken2 background arm "
                         "into agreement and false calls. Without it that arm is reported "
                         "as an upper bound, by name")
    ap.add_argument("--seed", type=int, default=1)
    args = ap.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)

    best: dict[str, dict[str, dict]] = {}
    for spec in args.hits:
        index, path = spec.split("=", 1)
        # Resolving the class here means an undeclared index refuses before any arm is
        # counted, not after a table has been written that a reader would have to audit.
        reference_classes.reference_class(index)
        best[index] = best_per_index(Path(path), index)
        print(f"{index} ({reference_classes.reference_class(index)}): "
              f"{len(best[index])} queries with a hit", flush=True)

    viral_indexes = sorted(i for i in best if reference_classes.is_viral_reference(i))
    other_indexes = sorted(i for i in best if i not in viral_indexes)
    if not viral_indexes:
        raise SystemExit("no index given on --hits is of a viral class, so this run cannot "
                         "produce a viral call and the measurement is vacuous")

    #: contig -> the best viral row at the operating point
    called: dict[str, dict] = {}
    for index in viral_indexes:
        for q, row in best[index].items():
            if row["bitscore"] < OPERATING_BITSCORE:
                continue
            if q not in called or row["bitscore"] > called[q]["bitscore"]:
                called[q] = row

    # The `hidden_by_max_bitscore` arm: a viral call whose evidence row the old
    # one-row-per-contig rule would have replaced with a non-viral index's row.
    hidden = sorted(
        q for q, row in called.items()
        if any(q in best[o] and best[o][q]["bitscore"] > row["bitscore"]
               for o in other_indexes))

    arms = arms_from_committed(args.members)
    backgrounds, taxids = background_arms(args.evidence)
    arms.update(backgrounds)

    # The split that turns `background_taxonomic`'s upper bound into a false-call rate.
    # Dropped BY NAME when no taxonomy is given, never silently: an unsplit arm reported
    # as a false-call rate would count every genuine virus Kraken2 named as a false call.
    split = {"state": "not supplied - --nodes-dmp was not given, so this arm is an upper "
                      "bound on the false-call rate and includes genuine viruses the "
                      "nucleotide route named"}
    if args.nodes_dmp:
        viral_tax = viral_taxids(args.nodes_dmp)
        members = arms["background_taxonomic"]
        cells = collections.Counter()
        for m in members:
            k2_viral = taxids.get(m, "") in viral_tax
            cells[(k2_viral, m in called)] += 1
        cellular = cells[(False, True)] + cells[(False, False)]
        split = {
            "state": "measured",
            "nodes_dmp": str(args.nodes_dmp),
            "viral_taxids_in_taxonomy": len(viral_tax),
            "kraken2_viral_and_protein_viral": cells[(True, True)],
            "kraken2_viral_and_protein_silent": cells[(True, False)],
            "kraken2_cellular_and_protein_viral": cells[(False, True)],
            "kraken2_cellular_and_protein_silent": cells[(False, False)],
            "false_call_rate_on_kraken2_cellular": (
                round(cells[(False, True)] / cellular, 6) if cellular else None),
            "what_the_cells_mean": "row 1 is two instruments agreeing, which is not a "
                                   "false call. Only the third cell is a false call, and "
                                   "its denominator is the contigs Kraken2 placed OUTSIDE "
                                   "Viruses",
            "the_bias_that_remains": "Kraken2 at confidence 0.1 is itself conservative on "
                                     "contigs - results/public_health_view/ measured its "
                                     "viral calls collapsing from 1,021 to 11 at that "
                                     "setting, and the survivors being the SHORT ones - "
                                     "so a contig it placed outside Viruses is not "
                                     "established as non-viral and this rate is an upper "
                                     "bound too, just a much tighter one",
        }

    out_rows = []
    per_arm = {}
    for arm, members in arms.items():
        hits = [called[m] for m in members if m in called]
        bands = collections.Counter(reference_classes.band(h["pident"]) for h in hits)
        per_arm[arm] = {
            "asked": len(members),
            "reported_viral_after": len(hits),
            "reported_viral_before": 0,
            "frac_after": round(len(hits) / len(members), 6) if members else None,
            "hidden_by_max_bitscore": sum(1 for m in members if m in set(hidden)),
            "by_band": dict(sorted(bands.items())),
            "identity_median": (round(sorted(h["pident"] for h in hits)[len(hits) // 2], 1)
                                if hits else None),
            "coverage_median": (round(sorted(h["query_coverage"] for h in hits
                                             if h["query_coverage"] is not None
                                             )[len(hits) // 2], 4) if hits else None),
        }
        for m in members:
            if m in called:
                row = dict(called[m])
                row.update({"arm": arm, "contig": m,
                            "band": reference_classes.band(row["pident"])})
                out_rows.append(row)

    with open(args.out / f"viral_calls_by_arm_s{args.seed}.tsv", "w", newline="") as fh:
        cols = ["arm", "contig", "index", "subject", "pident", "aln_aa", "evalue",
                "bitscore", "query_coverage", "band"]
        w = csv.DictWriter(fh, fieldnames=cols, delimiter="\t", extrasaction="ignore")
        w.writeheader()
        w.writerows(out_rows)

    manifest = {
        "what_this_is": "what the cascade reports as a viral call, per arm, before and "
                        "after the reference-class fix",
        "operating_bitscore": OPERATING_BITSCORE,
        "indexes": {i: reference_classes.reference_class(i) for i in best},
        "viral_indexes": viral_indexes,
        "queries_with_any_hit": {i: len(best[i]) for i in best},
        "library_called_viral": len(called),
        "hidden_by_max_bitscore": {
            "contigs": len(hidden),
            "what_it_means": "a viral hit at the operating point whose best row across "
                             "all indexes came from a non-viral index. Before the evidence "
                             "key became (contig, index) these contigs' viral evidence did "
                             "not leave classify_contigs.py at all, so declaring the "
                             "index's class would not have recovered them",
            "sample": hidden[:20],
        },
        "reported_before_anywhere": 0,
        "why_before_is_zero": "tier 1 emitted no call list. The count is zero by "
                              "construction and is written as an explicit census because "
                              "an empty table and an output that was never produced look "
                              "identical",
        "arms": per_arm,
        "background_taxonomic_split": split,
        "band_warning": reference_classes.band_warning(),
        "what_a_call_does_not_claim": "the subject is the nearest NAMED relative in a name "
                                      "test. No host, no threat, no importance (SPEC 5.2)",
        "seed": args.seed,
        "reference_class_provenance": reference_classes.provenance_fields(),
        "provenance": provenance.provenance(__file__),
    }
    (args.out / f"viral_call_arms_s{args.seed}.json").write_text(
        json.dumps(manifest, indent=2, sort_keys=True) + "\n")
    print(json.dumps({k: {kk: vv for kk, vv in v.items() if kk != "by_band"}
                      for k, v in per_arm.items()}, indent=2))


if __name__ == "__main__":
    main()
