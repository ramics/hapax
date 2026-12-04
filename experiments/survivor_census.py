#!/usr/bin/env python3
"""What the calls that survive the region contest ARE, by subject description and by length.

WHY A CENSUS BEFORE ANY CUT. `results/region_contest/` leaves 110 calls of 7,046 on real
Kraken2-named background and says it cannot tell whether they are genuine prophage-borne
calls or residual error. Both readings imply opposite actions: error should be cut, and a
prophage-borne call is the tool working. So the first thing measured here is not a filter,
it is what the residue is made of - the description of the viral protein each call names,
how many distinct viral regions the contig carries, and all of it stratified at 1,500 nt,
because `results/region_contest/` measured the uncontrolled survivor-shape figure to be
four-fold wrong in the direction that flattered the rule.

THE DESCRIPTION IS A NAME, NOT A VERDICT. `integrase`, `transposase` and `hypothetical
protein` are what the depositor wrote on a RefSeq record. Counting them says what the index
answered with; it does not establish that an integrase call is wrong - integrases are
genuinely viral proteins and are also genuinely all over bacterial genomes, which is the
whole difficulty. The census is reported as a distribution with that sentence attached, and
nothing downstream keys a decision off a word in a description.
"""
from __future__ import annotations

import argparse
import collections
import gzip
import json
import re
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))

import false_call_cut as fcc
import provenance
import reference_classes
import region_contest as rc

LENGTH_FLOOR = 1500

#: Word groups counted in the description census. Deliberately coarse and deliberately
#: NON-exhaustive: the point is to see whether the residue is dominated by mobile-element and
#: shared-domain proteins, not to build a classifier out of regular expressions. Everything
#: that matches none of them is counted as `other`, with examples printed.
GROUPS = {
    "integrase_recombinase": r"integrase|recombinase|resolvase|excisionase",
    "transposase_mobile": r"transposase|transposon|insertion sequence|\bIS\d",
    "hypothetical_unnamed": r"hypothetical|unnamed|uncharacteri[sz]ed|putative protein|ORF",
    "structural_capsid_tail": r"capsid|tail|portal|baseplate|head|coat protein|virion",
    "replication_polymerase": r"polymerase|helicase|primase|replicat|RdRp|nuclease",
    "packaging_terminase": r"terminase|packaging",
    "lysis_holin": r"holin|lysin|lysozyme|endolysin",
    "nucleotide_metabolism": r"kinase|reductase|transferase|synthetase|dehydrogenase|ligase",
    "regulatory": r"repressor|activator|antitermination|sigma|transcription",
}


def descriptions(faa: Path, names: set[str]) -> dict[str, str]:
    opener = gzip.open if faa.suffix == ".gz" else open
    out = {}
    with opener(faa, "rt") as src:
        for line in src:
            if not line.startswith(">"):
                continue
            acc, _, rest = line[1:].strip().partition(" ")
            if acc in names:
                out[acc] = rest
    return out


def group_of(desc: str) -> str:
    for name, pat in GROUPS.items():
        if re.search(pat, desc, re.I):
            return name
    return "other"


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--viral-faa", type=Path, required=True)
    ap.add_argument("--viral-hits", type=Path, required=True)
    ap.add_argument("--cellular-hits", action="append", default=[], metavar="INDEX=PATH",
                    required=True)
    ap.add_argument("--members", type=Path, required=True)
    ap.add_argument("--arm-fasta", type=Path, required=True)
    ap.add_argument("--subject-cellular-hits", type=Path, default=None,
                    help="the implicated viral subjects searched against the cellular "
                         "comparator. Given, the census is reported for the survivors of "
                         "the witness arm as well as of the contest, because the question "
                         "'what is left' has a different answer after each stage.")
    ap.add_argument("--operating-bitscore", type=float, default=50.0)
    ap.add_argument("--seed", type=int, default=1)
    ap.add_argument("--out", type=Path, required=True)
    args = ap.parse_args()

    names = [l.strip() for l in args.members.read_text().splitlines() if l.strip()]
    lengths = {}
    nm = None
    for line in args.arm_fasta.open():
        if line.startswith(">"):
            nm = line[1:].split()[0]
            lengths[nm] = 0
        elif nm:
            lengths[nm] += len(line.strip())
    viral = rc.read_hsps(args.viral_hits)
    overlap, margin = rc.production_point()
    subject_cellular = (rc.read_hsps(args.subject_cellular_hits, program="diamond_blastp")
                        if args.subject_cellular_hits else {})
    witness_point = fcc.arm_grid("B_subject_witness")["production_point"]

    out = {"script": "experiments/survivor_census.py", **provenance.provenance(__file__),
           "seed": args.seed, "arm_members": len(names), "length_floor": LENGTH_FLOOR,
           "contest_point": {"overlap": overlap, "margin_bits": margin},
           "what_a_description_is": (
               "the words the depositor put on a RefSeq record. An `integrase` call is not "
               "established as wrong by the word: integrases are genuinely viral proteins "
               "and are genuinely all over bacterial genomes, which is the difficulty "
               "itself. This is a distribution, not a verdict, and nothing keys a decision "
               "off it."),
           "comparators": {}}

    for spec in args.cellular_hits:
        index, _, path = spec.partition("=")
        cellular = rc.read_hsps(Path(path))
        kept, regions, call = [], {}, {}
        for name in names:
            vs = viral.get(name, [])
            if not vs or max(v["bits"] for v in vs) < args.operating_bitscore:
                continue
            r = rc.contest(vs, cellular.get(name, []), overlap=overlap, margin=margin,
                           operating_bitscore=args.operating_bitscore)
            if r["call"] is None:
                continue
            kept.append(name)
            regions[name] = len(fcc._non_overlapping(r["survivors"]))
            call[name] = r["call"]
        stages = {"after_the_contest": kept}
        if subject_cellular:
            stages["after_the_contest_and_the_witness_arm"] = [
                n for n in kept
                if fcc.witness_refuses(call[n], subject_cellular,
                                       overlap=float(witness_point["overlap"]),
                                       margin=float(witness_point["margin_bits"])) is None]
        desc = descriptions(args.viral_faa, {c["subject"] for c in call.values()})
        per_stage = {}
        for stage, survivors in stages.items():
            bands = {
                "all": survivors,
                f"ge{LENGTH_FLOOR}": [k for k in survivors
                                      if lengths.get(k, 0) >= LENGTH_FLOOR],
                f"lt{LENGTH_FLOOR}": [k for k in survivors
                                      if lengths.get(k, 0) < LENGTH_FLOOR]}
            per_band = {}
            for band, members in bands.items():
                g = collections.Counter(group_of(desc.get(call[m]["subject"], ""))
                                        for m in members)
                reg = collections.Counter(min(regions[m], 4) for m in members)
                lens = sorted(lengths.get(m, 0) for m in members)
                # THE STRATUM THAT DECIDES HOW TO READ THE RATE. A survivor whose best viral
                # protein hit is at reference_classes.json's `reference or near-reference`
                # band is not well described as a false call at all: it is a near-identical
                # match to a named virus on a contig Kraken2 named something else, and
                # Kraken2 at confidence 0.1 is measured conservative on contigs
                # (results/public_health_view/). The band is imported, not chosen here.
                idb = collections.Counter(
                    reference_classes.band(call[m]["pident"]) for m in members)
                per_band[band] = {
                    "survivors": len(members),
                    "rate_of_the_whole_arm": (round(len(members) / len(names), 6)
                                              if names else None),
                    "median_contig_nt": lens[len(lens) // 2] if lens else None,
                    "identity_bands": dict(sorted(idb.items(), key=lambda kv: -kv[1])),
                    "subject_description_groups": dict(sorted(g.items(),
                                                              key=lambda kv: -kv[1])),
                    "distinct_surviving_viral_regions": {str(k): v
                                                         for k, v in sorted(reg.items())},
                    "subjects": sorted(
                        {f"{call[m]['pident']:.1f}% {desc.get(call[m]['subject'], '?')}"
                         for m in members}) if len(members) <= 60 else "too many to list",
                }
            per_stage[stage] = per_band
        out["comparators"][index] = per_stage

    args.out.mkdir(parents=True, exist_ok=True)
    p = args.out / f"survivor_census_s{args.seed}.json"
    p.write_text(json.dumps(out, indent=2, sort_keys=True) + "\n")
    print(json.dumps({"wrote": str(p),
                      "survivors": {k: {s_: b["all"]["survivors"]
                                        for s_, b in v.items()}
                                    for k, v in out["comparators"].items()}}, indent=2))


if __name__ == "__main__":
    main()
