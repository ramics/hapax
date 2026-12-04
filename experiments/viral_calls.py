#!/usr/bin/env python3
"""Read the viral calls out of a removal-evidence table. One implementation, two callers.

WHAT A VIRAL CALL IS HERE. A contig whose tier-1 removal was justified by a protein hit, at
the run's own operating point, against an index `reference_classes.json` declares of a viral
class. Nothing is searched, nothing new is thresholded, and nothing extra is subtracted: the
hit already happened and already removed the contig, and this reads it instead of discarding
it.

WHY IT IS A MODULE AND NOT A BLOCK IN `classify_contigs.py`. Two callers need it and the repo
has twice paid for the second writer not knowing what the first was fixing:

  - `classify_contigs.py` emits the calls beside the split it writes, at the moment of the
    search, so a fresh run reports them without a second pass;
  - the `viralcalls` driver stage reads a committed `removal_evidence.tsv`, which is what
    lets the fix be applied to runs that are already on disk - the five production runs and
    `results/holdout_cascade/` - without re-running a cascade whose Kraken2 and SILVA
    indexes are 33 GB.

Both go through `calls_from_rows`, so the number in a run directory and the number in a
re-read of its evidence table cannot differ.

WHAT IT REFUSES TO DO. No ordering by distance: ordering by distance is ordering by database
proximity, measured dead on this project's one positive, where identity ordering puts the
withheld genome at the 93.46th percentile of the pile that removed it. No score. No flag. The
output is a list with a census on it and a band label beside each identity, and the band is a
reading rather than a call.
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
from loud import Preflight

#: The columns a call carries. Subject, distance, extent, and the band as a reading.
CALL_COLUMNS = ["contig", "contig_nt", "index", "index_class", "subject", "pident",
                "aln_aa", "evalue", "bitscore", "query_coverage", "band", "tier"]


def calls_from_rows(rows, *, operating_bitscore: float) -> tuple[list[dict], dict]:
    """Every viral call in an evidence table, with the census that makes zero readable.

    `rows` are dicts with at least `contig`, `route`, `index`, `bitscore` and `pident`;
    the TSV's own columns satisfy that, and so does the in-memory row
    `classify_contigs.py` builds.

    THE CENSUS IS NOT OPTIONAL. An empty call list, a table from a run that searched no
    viral index, and a stage that never ran all produce the same empty file. So the
    returned census says how many contigs were asked, how many were identified, which
    index classes were in play, and whether a call was possible at all.
    """
    classes = {}
    identified, protein_rows = set(), 0
    calls: list[dict] = []
    for row in rows:
        contig = row["contig"]
        identified.add(contig)
        index = (row.get("index") or "").strip()
        if not index:
            continue
        cls = classes.setdefault(index, reference_classes.reference_class(index))
        if (row.get("route") or "") != "protein":
            continue
        protein_rows += 1
        bits = float(row["bitscore"])
        if bits < operating_bitscore or cls not in reference_classes.VIRAL_CLASSES:
            continue
        pident = float(row["pident"])
        cov = row.get("query_coverage")
        calls.append({
            "contig": contig,
            "contig_nt": int(row["contig_nt"]) if row.get("contig_nt") else None,
            "index": index, "index_class": cls,
            "subject": row.get("subject") or row.get("subject_or_taxon"),
            "pident": pident, "aln_aa": row.get("aln_aa"), "evalue": row.get("evalue"),
            "bitscore": bits,
            "query_coverage": float(cov) if cov not in (None, "") else None,
            "band": reference_classes.band(pident),
            "tier": row.get("tier"),
        })

    # One call per contig: the best-scoring viral row, where two viral indexes both hit.
    by_contig: dict[str, dict] = {}
    for call in calls:
        prev = by_contig.get(call["contig"])
        if prev is None or call["bitscore"] > prev["bitscore"]:
            by_contig[call["contig"]] = call
    kept = [by_contig[c] for c in sorted(by_contig)]

    viral_indexes = sorted(i for i, c in classes.items()
                           if c in reference_classes.VIRAL_CLASSES)
    bands = collections.Counter(c["band"] for c in kept)
    pidents = sorted(c["pident"] for c in kept)
    covs = sorted(c["query_coverage"] for c in kept if c["query_coverage"] is not None)
    census = {
        "what_this_is": "contigs whose tier-1 removal was justified by a hit against an "
                        "index of a viral class. The subtraction is unchanged; what "
                        "changes is that it is no longer silent",
        "spec": "SPEC.md 4.5, 5.1",
        "operating_bitscore": operating_bitscore,
        "contigs_identified": len(identified),
        "protein_rows": protein_rows,
        "contigs_called_viral": len(kept),
        "rows_before_one_per_contig": len(calls),
        "frac_of_identified": (round(len(kept) / len(identified), 6)
                               if identified else None),
        "index_classes": dict(sorted(classes.items())),
        "indexes_a_call_could_come_from": viral_indexes,
        "no_viral_index_in_this_table": not viral_indexes,
        "why_that_is_recorded": "zero calls from a table that searched a viral index and "
                                "zero calls from a table that could not produce one look "
                                "identical in the output",
        "by_band": dict(sorted(bands.items())),
        "identity_percent_quartiles": ([pidents[len(pidents) // 4],
                                        pidents[len(pidents) // 2],
                                        pidents[3 * len(pidents) // 4]]
                                       if pidents else None),
        "query_coverage_quartiles": ([covs[len(covs) // 4], covs[len(covs) // 2],
                                      covs[3 * len(covs) // 4]] if covs else None),
        "band_warning": reference_classes.band_warning(),
        "what_it_does_not_claim": "the subject is the nearest NAMED relative in a name "
                                  "test, not an identification, and what a record IS is a "
                                  "different axis from what it INFECTS (SPEC 5.2). No "
                                  "host, no threat, no importance",
        "ordering": "input order. Ordering by distance is ordering by database proximity, "
                    "which is dead by measurement: identity ordering puts the one known "
                    "withheld genome at the 93.46th percentile of the pile that removed it",
    }
    return kept, census


def write_calls(path: Path, calls: list[dict]) -> None:
    with open(path, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=CALL_COLUMNS, delimiter="\t",
                           extrasaction="ignore")
        w.writeheader()
        for call in calls:
            w.writerow({k: ("" if call.get(k) is None else call.get(k))
                        for k in CALL_COLUMNS})


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--evidence", type=Path, required=True,
                    help="a removal_evidence.tsv written by classify_contigs.py")
    ap.add_argument("--out", type=Path, required=True)
    ap.add_argument("--operating-bitscore", type=float, default=50.0,
                    help="the same floor the removal used. Not a new threshold: a row is "
                         "a call because it already cleared this and removed the contig")
    ap.add_argument("--seed", type=int, default=1,
                    help="unused: the input is a committed table, but the repo requires it")
    ap.add_argument("--preflight", action="store_true")
    args = ap.parse_args()

    # The vocabulary is resolved before any row is read, so an index nobody declared is a
    # refusal at preflight rather than after a table has been written. `reference_classes`
    # raises for an undeclared index on purpose: defaulting to background is exactly how
    # the holdout virus was lost, so a new index is declared or the stage refuses.
    pre = Preflight("viral_calls.py")
    pre.file(args.evidence, "removal evidence")
    pre.file(reference_classes.CLASSES, "the reference-class declarations")
    if args.evidence and Path(args.evidence).exists():
        with Path(args.evidence).open() as fh:
            seen = {row["index"] for row in csv.DictReader(fh, delimiter="\t")
                    if row.get("index")}
        for index in sorted(seen):
            try:
                reference_classes.reference_class(index)
            except reference_classes.UnknownReference as exc:
                pre.require(False, str(exc))
    pre.done(args.preflight)
    args.out.mkdir(parents=True, exist_ok=True)

    with args.evidence.open() as fh:
        rows = list(csv.DictReader(fh, delimiter="\t"))
    if not rows:
        raise SystemExit(f"{args.evidence} has no rows: that is 'no evidence table', not "
                         f"'no calls'")
    calls, census = calls_from_rows(rows, operating_bitscore=args.operating_bitscore)
    write_calls(args.out / "viral_calls.tsv", calls)
    census["evidence_file"] = str(args.evidence)
    census["seed"] = args.seed
    census["reference_class_provenance"] = reference_classes.provenance_fields()
    census["provenance"] = provenance.provenance(__file__)
    (args.out / "viral_calls.json").write_text(
        json.dumps(census, indent=2, sort_keys=True) + "\n")
    # THE PROVENANCE FIELDS ARE AT THE TOP LEVEL, not nested under "provenance". The
    # driver reads `script_sha256` off this manifest to pin the code that produced the
    # stage, and a nested copy reads as absent - which is what it did on the first run of
    # this stage, failing with "its manifest carries no script_sha256". Same shape as
    # `removal_shortlist.py`'s, deliberately.
    (args.out / "viral_calls_manifest.json").write_text(
        json.dumps({"script": "experiments/viral_calls.py",
                    **provenance.provenance(__file__),
                    "seed": args.seed, "evidence": str(args.evidence),
                    "operating_bitscore": args.operating_bitscore,
                    "contigs_called_viral": census["contigs_called_viral"],
                    "parameters": {k: (str(v) if isinstance(v, Path) else v)
                                   for k, v in vars(args).items()},
                    "consulted": [
                        {"role": "removal evidence", "path": str(args.evidence)},
                        {"role": "reference-class declarations",
                         "path": str(reference_classes.CLASSES)}],
                    "reference_class_provenance":
                        reference_classes.provenance_fields()},
                   indent=2, sort_keys=True) + "\n")
    print(json.dumps({k: v for k, v in census.items()
                      if k in ("contigs_identified", "contigs_called_viral",
                               "index_classes", "indexes_a_call_could_come_from",
                               "by_band", "identity_percent_quartiles",
                               "query_coverage_quartiles")}, indent=2))


if __name__ == "__main__":
    main()
