#!/usr/bin/env python3
"""Index protein accession -> ICTV family, parsed from the RefSeq viral release's gpff.

WHY THIS SCRIPT EXISTS AT ALL. `experiments/distant_range.py distance --protein-family` takes
a JSON mapping, and `results/distant_range/` was produced with one built by hand at the shell.
A file nothing in the repo can rebuild is a number without provenance, which is the rule
CLAUDE.md states for figures and applies here identically: the family-holdout tier of that
report could not be reproduced from a committed script plus a seed. This is that script, and
re-running it on the same release reproduces the mapping exactly.

WHY THE gpff AND NOT A TAXONOMY SERVICE. data/MANIFEST.md records the gpff as the taxonomy
source for exactly this purpose. It is per-protein, so no genome-to-protein join has to be
guessed, and the lineage it carries dates from the same release as the index the tier removes
from - a taxonomy API call would date from a different day and could place a protein in a
family the index build never saw.

WHY UNPLACED PROTEINS ARE OMITTED RATHER THAN GIVEN A PLACEHOLDER. A protein whose ORGANISM
lineage names no family is left out of the mapping, and `genome_of_protein` then reads "",
which is never treated as a family: it stays in every family-held-out index. That makes the
holdout remove LESS than it claims and so flatters hapax, and that direction is recorded in
that function's docstring rather than corrected. A placeholder string would instead collide
every unplaced protein into one pseudo-family and remove them together, which is a removal
with no relation to the query.
"""
from __future__ import annotations

import argparse
import gzip
import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))

import provenance


def families(gpff: Path) -> tuple[dict[str, str], dict[str, int]]:
    """Walk the gpff once, streaming: it is 237 MB compressed and holding it is pointless.

    The ORGANISM block is the record's lineage, continued over as many lines as it needs, and
    a family is any token ending in `viridae`. Matched on the suffix rather than on a list of
    families, because a release introduces families faster than any list in this repo is
    updated, and an unknown family silently read as unplaced is the failure this mapping
    exists to avoid.
    """
    mapping: dict[str, str] = {}
    census = {"records": 0, "placed": 0, "unplaced": 0}
    acc = None
    lineage: list[str] = []
    in_organism = False

    def close() -> None:
        nonlocal acc, lineage, in_organism
        if acc is None:
            return
        census["records"] += 1
        fam = next((t for t in " ".join(lineage).replace(";", " ").split()
                    if t.endswith("viridae")), "")
        if fam:
            mapping[acc] = fam
            census["placed"] += 1
        else:
            census["unplaced"] += 1
        acc, lineage, in_organism = None, [], False

    with gzip.open(gpff, "rt") as fh:
        for line in fh:
            if line.startswith("VERSION"):
                parts = line.split()
                if len(parts) > 1:
                    acc = parts[1]
            elif line.startswith("  ORGANISM"):
                in_organism = True
                lineage.append(line.split("ORGANISM", 1)[1])
            elif in_organism and line.startswith("            "):
                lineage.append(line)
            elif line.startswith("//"):
                close()
            elif not line.startswith(" "):
                in_organism = False
    close()
    return mapping, census


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--gpff", type=Path, required=True,
                    help="the release's viral.*.protein.gpff.gz - the same release the index "
                         "was built from, not a newer one")
    ap.add_argument("--out", type=Path, required=True)
    ap.add_argument("--seed", type=int, default=1, help="unused; the parse is deterministic")
    args = ap.parse_args()

    mapping, census = families(args.gpff)
    if not mapping:
        raise SystemExit(
            f"{args.gpff} placed no protein in any family. An empty mapping makes every "
            f"family holdout remove nothing and read as a holdout that cost nothing, which "
            f"is the same output as the holdout working.")
    args.out.write_text(json.dumps(mapping) + "\n")
    manifest = {
        "script": "experiments/protein_family_map.py",
        **provenance.provenance(__file__),
        "seed": args.seed,
        "gpff": str(args.gpff),
        "gpff_sha256": provenance._sha(args.gpff),
        "census": census,
        "families": len(set(mapping.values())),
        "why_unplaced_are_omitted": (
            "an unplaced protein stays in every family-held-out index, so the holdout "
            "removes less than it claims and flatters hapax - recorded, not corrected"),
    }
    args.out.with_suffix(".manifest.json").write_text(json.dumps(manifest, indent=2) + "\n")
    print(json.dumps({"census": census, "families": manifest["families"]}, indent=2))


if __name__ == "__main__":
    main()
