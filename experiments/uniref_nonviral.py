#!/usr/bin/env python3
"""Build the wide cellular comparator: UniRef50 with the viral clusters removed by lineage.

WHY THIS EXISTS. `results/region_contest/` removes a viral call where a CELLULAR protein
explains the same region of the same contig better, and it removed 92.5% of the protein
tier's false calls that way. Its comparator is Swiss-Prot with viral entries dropped:
557,962 reviewed, model-organism-weighted sequences. Wastewater is neither reviewed nor
model-organism-weighted, and 25.5% of the calls that survive the contest have no significant
cellular protein anywhere on the contig. This repo's own measured lesson is that WHICH index
you consult beats how fast you consult it by orders of magnitude (CLAUDE.md), and it had not
been applied to the comparator.

A LINEAGE TEST, NOT A NAME TEST. `sprot_nonviral` drops entries whose description names a
virus, phage, viridae or viroid, and `results/region_contest/` records the cost: a prophage
protein annotated only as a bacterial gene stays in, so the rule refuses some genuine
prophage-borne calls. Every UniRef50 header carries `TaxID=`, so the filter here walks the
NCBI taxonomy to Viruses (10239) instead of matching four words. Headers with no parsable
TaxID are COUNTED and kept, with the count reported: an unparsable header silently dropped
would shrink the comparator for a reason nothing records, and silently kept is the same
defect in the other direction - so it is kept and said.

THE RESIDUAL BIAS, STATED. UniRef50 clusters at 50% identity and the header's taxon is the
REPRESENTATIVE's. A cluster whose representative is cellular can hold viral members, so this
filter leaves viral content in the comparator. That makes the comparator MORE able to reject
a genuine virus - the bias runs against sensitivity, which is the direction a background arm
cannot see, which is why `experiments/false_call_cut.json` puts the ladder and the withheld
genome in the must-measure list rather than the arms.
"""
from __future__ import annotations

import argparse
import gzip
import json
import re
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))

import viral_call_arms

TAXID = re.compile(r"\bTaxID=(\d+)")
#: Minimum clusters expected out of a real UniRef50 release. A filter that emitted a few
#: thousand sequences would read as a working comparator and lose every contest, which is
#: silently the same thing as not running the rule at all.
MIN_KEPT = 1_000_000


class NotAUniRefRelease(RuntimeError):
    """Raised rather than writing a comparator too small to contest anything."""


def filter_stream(src, out, viral_taxids: set[str], viral_out=None) -> dict:
    """Split the release in two by lineage. Both halves are useful.

    `viral_out` is the half this filter DROPS, and it is not a by-product: it is the control
    arm. Searched and concatenated onto the kept half's hit table it reconstructs the
    UNFILTERED comparator exactly as far as the contest can tell - the contest reads the best
    overlapping bitscore, and the best of two unions is the union's best - so arm A's control
    costs one small index instead of a second 30 GB one. A control that could not be afforded
    is a control that does not exist.
    """
    kept = dropped = no_taxid = 0
    write = False
    for line in src:
        if line.startswith(">"):
            m = TAXID.search(line)
            if m is None:
                no_taxid += 1
                write = True
            else:
                write = m.group(1) not in viral_taxids
            kept += write
            dropped += not write
        if write:
            out.write(line)
        elif viral_out is not None:
            viral_out.write(line)
    return {"kept": kept, "dropped_viral_lineage": dropped,
            "kept_with_no_parsable_taxid": no_taxid}


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--uniref", type=Path, required=True)
    ap.add_argument("--nodes-dmp", type=Path, required=True)
    ap.add_argument("--out", type=Path, required=True,
                    help="FASTA to write; may be a FIFO, so the 9 GB release is filtered "
                         "straight into `diamond makedb` without a 7 GB intermediate")
    ap.add_argument("--out-viral", type=Path, default=None,
                    help="the half this filter drops - the viral clusters. Searched and "
                         "concatenated onto the kept half it reconstructs the unfiltered "
                         "comparator for the contest, which is arm A's control that must be "
                         "able to fail.")
    ap.add_argument("--census", type=Path, required=True)
    args = ap.parse_args()

    viral = viral_call_arms.viral_taxids(args.nodes_dmp)
    opener = gzip.open if args.uniref.suffix == ".gz" else open
    with opener(args.uniref, "rt") as src, args.out.open("w") as out:
        if args.out_viral is None:
            census = filter_stream(src, out, viral)
        else:
            with args.out_viral.open("w") as vout:
                census = filter_stream(src, out, viral, viral_out=vout)
    census.update({"uniref": str(args.uniref), "nodes_dmp": str(args.nodes_dmp),
                   "viral_taxids_in_taxonomy": len(viral),
                   "filter": "lineage to Viruses (10239), not a name test"})
    args.census.write_text(json.dumps(census, indent=2, sort_keys=True) + "\n")
    print(json.dumps(census, indent=2, sort_keys=True))
    if census["kept"] < MIN_KEPT:
        raise NotAUniRefRelease(
            f"kept {census['kept']} sequences, under {MIN_KEPT}: that is not a UniRef50 "
            f"release, and a comparator this small loses every contest silently, which is "
            f"indistinguishable from the rule not running")


if __name__ == "__main__":
    main()
