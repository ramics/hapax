"""The length- and composition-matched null for `structure_range`, and its tokens.

WHY A SECOND NULL, measured rather than assumed (declaration amendment 2). The declared
null is `shuffle_control`'s dinucleotide shuffle of the genomes, which puts the gene caller
and the translator inside the control -- and it CANNOT be length-matched, because a shuffled
genome holds no long open reading frames. On this panel its 448 ORFs have a median length of
141 residues and a maximum of 630, against the real queries' median 659 and maximum 13,556.
A bit score grows with alignable length, so a threshold fitted on that null alone is
permissive exactly where the placements live, and the headline would have rested on a
control that does not cover its own regime.

So this is the other half: each real query's own amino acids permuted, through
`shuffle_control.shuffle_arm(kind="mono")`, imported and never reimplemented. Same length,
same composition, same translator, same profiles, and `check_shuffle` refuses a permutation
that came back as its input rather than passing it through -- the failure mode that supplied
304 of 304 of a null's significant hits once already. It skips the gene caller, which the
contig shuffle covers. Neither null alone is the control; the threshold is fitted on both
and the stricter one is reported.

WHY A SEPARATE SCRIPT. `structure_range_tokens.py` was in flight when this null was added,
and editing a script while a run of it is running stamps the new hash onto the old code's
output (CLAUDE.md, and it has cost this repository two restarts). The token cache is keyed
by each sequence's own sha256, so this writes into the same cache and the scoring pass reads
both nulls from it.

    python experiments/structure_range_protnull.py --seed 1 \\
        --real /home/user/wk/sr/real.faa --work /home/user/wk/sr \\
        --prostt5 /home/user/stage/prostt5 \\
        --foldseek /home/user/stage/foldseek/bin/foldseek \\
        --out /home/user/wk/sr/protnull_s1.json
"""
from __future__ import annotations

import argparse
import json
import os
import random
import statistics
import sys
import time
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))

import provenance  # noqa: E402
import shuffle_control  # noqa: E402
import structure_sort as SS  # noqa: E402


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--real", type=Path, required=True)
    ap.add_argument("--prostt5", type=Path, required=True)
    ap.add_argument("--foldseek", type=Path, required=True)
    ap.add_argument("--threads", type=int, default=os.cpu_count() or 4)
    ap.add_argument("--seed", type=int, default=1)
    ap.add_argument("--work", type=Path, required=True)
    ap.add_argument("--out", type=Path, required=True)
    args = ap.parse_args(argv)

    started = time.time()
    rng = random.Random(args.seed)
    real = SS.read_fasta(args.real)
    arm = shuffle_control.shuffle_arm(real, rng, kind="mono")
    shuffled = {f"prot::{k}": v for k, v in arm["shuffled"].items()}
    if not shuffled:
        raise SystemExit("the protein shuffle returned nothing, which is a defect and not "
                         "a null: a control that cannot fire cannot fail")
    path = args.work / "protnull.faa"
    path.write_text("".join(f">{k}\n{shuffled[k]}\n" for k in sorted(shuffled)))

    _, price = SS.predict_tokens(
        shuffled, args.foldseek, args.prostt5, args.work / "prostt5", args.threads,
        cache=args.work / "tokens.json")

    summary = {
        "arm": "protein shuffle, length- and composition-matched",
        "kind": "mono",
        "census": arm["census"],
        "queries": len(shuffled),
        "residues": sum(map(len, shuffled.values())),
        "median_aa": statistics.median(len(v) for v in shuffled.values()),
        "max_aa": max(len(v) for v in shuffled.values()),
        "real_median_aa": statistics.median(len(v) for v in real.values()),
        "real_max_aa": max(len(v) for v in real.values()),
        "matched_exactly": "every query's length and amino-acid composition, by "
                           "construction; shuffle_control.check_shuffle refuses anything "
                           "that is not a permutation of its input or that is its input",
        "what_it_does_not_control": "the gene caller, which the contig-shuffle null does",
        "fasta": str(path),
        "prostt5": price,
        "declaration_sha256": provenance._sha(
            Path(__file__).resolve().parent / "structure_range.json")[:16],
        "seed": args.seed,
        **provenance.provenance(__file__),
        "seconds": round(time.time() - started, 1),
    }
    args.out.write_text(json.dumps(summary, indent=1))
    print(json.dumps({k: summary[k] for k in
                      ("queries", "residues", "median_aa", "max_aa", "census",
                       "prostt5")}, indent=1))
    return 0


if __name__ == "__main__":
    sys.exit(main())
