#!/usr/bin/env python3
"""Build the de-contaminated Swiss-Prot comparator, in one place.

WHY IT EXISTS AT ALL. Swiss-Prot as shipped is **3.14% viral by entry**, and on the twelve
ladder genomes 5,982 of 5,982 of its significant rows hit one of those entries
(`experiments/reference_classes.json`). A comparator that can answer with a virus turns the
region contest and the subject witness into virus-against-virus on exactly the material
they must not reject, which on the ladder costs 58 points of r20 RNA retention
(`results/region_contest/`'s control arm). So every cellular comparator in this repo is the
filtered index, and the shipped one exists only as that control.

WHY IT IS A MODULE AND NOT A HEREDOC. It was a heredoc, twice: once in
`experiments/false_call_cut_run.sh` and once about to be copied into
`experiments/prod_userdata.sh`, which is the shape of the two bugs `experiments/SHARED.md`
records - the same shuffle written twice in two days because the second writer did not know
which condition the first was fixing. The filter now has one implementation and the
recipes call it.

IT IS A NAME TEST, AND THAT IS A STATED LIMITATION RATHER THAN AN OVERSIGHT. It removes
what Swiss-Prot CALLS viral: an entry whose description or organism carries one of four
words. A prophage protein annotated as a bacterial gene stays in, so a rule using this
comparator refuses some genuine prophage-borne viral calls - the residual bias runs
AGAINST sensitivity, which is the direction that cannot inflate a specificity claim.
`experiments/uniref_nonviral.py` is the lineage test, and `results/false_call_cut/` arm A
measures what swapping to it costs: more than it buys.

THE COUNTS ARE THE RELEASE CHECK. On the release every number in this repo was measured
against, the filter keeps **557,962** and drops **18,111** of 576,073. A run that gets
different counts is on a different release and its numbers are not comparable to the
committed ones, which is why `--census` is written beside the index rather than inferred.
"""
from __future__ import annotations

import argparse
import gzip
import json
from pathlib import Path

#: The four words. Lower-cased substring match over the whole header, which is the
#: description AND the organism, because `OS=Escherichia phage` is as disqualifying as
#: `Capsid protein`. Kept as a module constant so a caller cannot quietly use three.
VIRAL_WORDS = ("virus", "phage", "viridae", "viroid")

#: Below this, something is wrong with the input rather than with the filter: a truncated
#: download, the wrong file, an empty stream. Raising beats writing a small index that
#: searches cleanly and removes almost nothing.
MIN_KEPT = 100_000


class NotASwissProtRelease(RuntimeError):
    """Raised rather than building an index from a truncated or wrong input."""


def filter_stream(src, out, *, viral_out=None) -> dict:
    """Write the non-viral entries of a Swiss-Prot FASTA stream, and census both halves.

    `viral_out`, when given, receives the half that was dropped. That half is not waste:
    it is the control comparator, and a control that was never written cannot fail.
    """
    kept = dropped = 0
    write = False
    for line in src:
        if line.startswith(">"):
            write = not any(w in line.lower() for w in VIRAL_WORDS)
            kept += write
            dropped += not write
        if write:
            out.write(line)
        elif viral_out is not None:
            viral_out.write(line)
    return {"kept": kept, "dropped_by_name": dropped, "entries": kept + dropped,
             "the_filter_is": "a NAME test over the header: " + ", ".join(VIRAL_WORDS),
             "what_it_does_not_remove": "a prophage protein annotated as a bacterial gene. "
                                        "The residual bias therefore runs AGAINST "
                                        "sensitivity, which cannot inflate a specificity "
                                        "claim."}


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--sprot", type=Path, required=True,
                    help="uniprot_sprot.fasta.gz, or an uncompressed FASTA")
    ap.add_argument("--out", type=Path, required=True)
    ap.add_argument("--out-viral", type=Path,
                    help="the dropped half, which is the control comparator")
    ap.add_argument("--census", type=Path)
    args = ap.parse_args()

    opener = gzip.open if args.sprot.suffix == ".gz" else open
    with opener(args.sprot, "rt") as src, args.out.open("w") as out:
        if args.out_viral:
            with args.out_viral.open("w") as vout:
                census = filter_stream(src, out, viral_out=vout)
        else:
            census = filter_stream(src, out)
    if census["kept"] < MIN_KEPT:
        raise NotASwissProtRelease(
            f"{args.sprot} yielded {census['kept']} non-viral entries, under "
            f"{MIN_KEPT}. The committed release keeps 557,962 of 576,073; this input is "
            f"truncated or is not Swiss-Prot, and an index built from it would search "
            f"cleanly while removing almost nothing.")
    if args.census:
        args.census.write_text(json.dumps(census, indent=1) + "\n")
    print(json.dumps({k: v for k, v in census.items() if isinstance(v, int)},
                     sort_keys=True))


if __name__ == "__main__":
    main()
