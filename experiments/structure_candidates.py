#!/usr/bin/env python3
"""Which of the unknown pile's 5,518 genes the structural profile is pointed at, and why.

WHY A SELECTION EXISTS AT ALL. `structure_sort.py` is the most expensive stage in the
cascade: ProstT5 writes a 3Di token per residue at 16.3 ms per residue on four CPU threads,
so the pile's whole residue - 5,518 genes, about 1.1 M residues - is most of a day of
translation before any search runs. The question this thread was given is what the
unidentified contigs ARE, and the answer does not need every gene: it needs the genes where
a structural profile has a chance of reading something, and one representative of each
thing that recurs.

THE RULE, FIXED BEFORE THE RUN, because a selection chosen after seeing which genes place
is a selection that reports its own choice:

  1. **Every gene of 251 residues or more.** A bit threshold is a length filter -
     `results/structure_sort/` placed 1.4% at <=150 aa against 40.0% above 400 - so the
     long genes are where the instrument has sensitivity, and they are also the genes a
     reader would ask about first.
  2. **The longest gene of every recurring protein group of five or more members**
     (`results/unknown_census/protein_groups_s1.tsv`). A group is one thing seen many
     times; naming its representative names all of them, and a group of 176 genes carries
     more of this library than any single long gene does.
  3. **Minus any contig the join test flagged.** One contig, so this changes nothing
     numerically, and it is in the rule because a flagged contig must not be given a
     family: that is the point of having measured the flag.

WHAT THE SELECTION BIASES, STATED. Rule 1 selects for length and rule 2 for recurrence, and
both run the same way as the stage's own sensitivity: the placement share this produces is
therefore HIGHER than the share the whole residue would give, and it is not an estimate of
that share. The denominator that can be compared with anything is the selection itself,
which is why this script writes its own census and the report quotes the selected count
beside the 5,518.

It writes two derived inputs from committed files - a filtered calls table and a FASTA of
the contigs those genes sit on - and nothing else. `structure_sort.py` re-calls the ORFs
itself and joins on `{contig}__orf{index}`, so the ids have to come from the same ORF
caller at the same floor, which is why the genes are selected by id out of the committed
census rather than re-called here.
"""
from __future__ import annotations

import argparse
import collections
import csv
import gzip
import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))

import provenance


def read_fasta(path: Path) -> dict[str, str]:
    op = gzip.open if str(path).endswith(".gz") else open
    seqs, name, buf = {}, None, []
    with op(path, "rt") as fh:
        for line in fh:
            if line.startswith(">"):
                if name is not None:
                    seqs[name] = "".join(buf)
                name, buf = line[1:].strip().split()[0], []
            else:
                buf.append(line.strip())
    if name is not None:
        seqs[name] = "".join(buf)
    return seqs


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--census", type=Path, required=True,
                    help="results/unknown_census/unknown_census_s1.json")
    ap.add_argument("--orfs", type=Path, required=True)
    ap.add_argument("--groups", type=Path, required=True)
    ap.add_argument("--calls", type=Path, required=True)
    ap.add_argument("--contigs", type=Path, required=True)
    ap.add_argument("--min-long-aa", type=int, default=251)
    ap.add_argument("--min-group-size", type=int, default=5)
    ap.add_argument("--seed", type=int, required=True)
    ap.add_argument("--out-calls", type=Path, required=True)
    ap.add_argument("--out-contigs", type=Path, required=True)
    ap.add_argument("--out", type=Path, required=True)
    args = ap.parse_args()

    census = json.loads(args.census.read_text())
    flagged = set(census["joins"]["flagged_unknown_contigs"])
    orfs = [r for r in csv.DictReader(open(args.orfs), delimiter="\t")
            if r["arm"] == "pile"]
    groups = list(csv.DictReader(open(args.groups), delimiter="\t"))

    long_genes = {r["orf"] for r in orfs if int(r["aa_len"]) >= args.min_long_aa}
    by_group = collections.defaultdict(list)
    for r in groups:
        if int(r["group_size"]) >= args.min_group_size:
            by_group[r["group_id"]].append(r)
    reps = {max(v, key=lambda r: int(r["aa_len"]))["orf"] for v in by_group.values()}
    chosen = (long_genes | reps)
    dropped_flagged = {o for o in chosen
                       if o.rsplit("__orf", 1)[0] in flagged}
    chosen -= dropped_flagged

    rows = list(csv.DictReader(open(args.calls), delimiter="\t"))
    header = list(rows[0])
    keep = [r for r in rows if r["orf"] in chosen]
    # the stage's own residue rule, reported here so the two counts can be compared
    residue = [r for r in keep if r["placed_at_gathering"] != "True"
               and r["relative_significant"] != "True"]

    args.out_calls.parent.mkdir(parents=True, exist_ok=True)
    with open(args.out_calls, "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(header)
        for r in keep:
            w.writerow([r[c] for c in header])

    contigs = read_fasta(args.contigs)
    wanted = sorted({r["contig"] for r in keep})
    args.out_contigs.parent.mkdir(parents=True, exist_ok=True)
    with open(args.out_contigs, "w") as fh:
        for n in wanted:
            fh.write(f">{n}\n{contigs[n]}\n")

    residues = sum(int(r["aa_len"]) for r in orfs if r["orf"] in chosen)
    manifest = {
        "what": "the genes the structural profile stage is pointed at, and the rule that "
                "chose them",
        "rule": ["every gene >= min_long_aa residues",
                 "the longest gene of every protein group with >= min_group_size members",
                 "minus every gene on a contig the join test flagged"],
        "bias": "selects for length and for recurrence, both in the direction of the "
                "stage's own sensitivity, so the placement share it produces is higher "
                "than the whole residue's and is not an estimate of it",
        "seed": args.seed,
        "seed_drives": "nothing; the rule is deterministic",
        "provenance": provenance.provenance(__file__),
        "inputs": {k: provenance.rel(v) for k, v in
                   (("census", args.census), ("orfs", args.orfs),
                    ("groups", args.groups), ("calls", args.calls),
                    ("contigs", args.contigs))},
        "parameters": {"min_long_aa": args.min_long_aa,
                       "min_group_size": args.min_group_size},
        "census": {
            "pile_genes": len(orfs),
            "long_genes": len(long_genes),
            "recurring_groups_at_or_above_min": len(by_group),
            "group_representatives": len(reps),
            "representatives_already_long": len(reps & long_genes),
            "dropped_on_a_join_flag": len(dropped_flagged),
            "selected_genes": len(chosen),
            "selected_rows_found_in_calls": len(keep),
            "of_those_in_the_stage_s_residue": len(residue),
            "selected_contigs": len(wanted),
            "selected_residues": residues,
            "prostt5_estimate_minutes": round(residues * 0.0163 / 60, 1),
        },
        "outputs": {"calls": provenance.rel(args.out_calls),
                    "contigs": provenance.rel(args.out_contigs)},
    }
    args.out.parent.mkdir(parents=True, exist_ok=True)
    args.out.write_text(json.dumps(manifest, indent=2) + "\n")
    print(json.dumps(manifest["census"], indent=2))


if __name__ == "__main__":
    main()
