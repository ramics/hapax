#!/usr/bin/env python3
"""Per-query labels nobody in this repo assigned: family from NCBI taxonomy, nucleic-acid
class from ICTV's own genome-composition call.

WHY THIS IS A SEPARATE SCRIPT WITH ITS OWN CENSUS. `results/bench_matched/`'s single most
load-bearing split is RNA against DNA: the aggregate ladder hides a one-sided result, and
that panel's composition was read by hand off twelve GenBank `LOCUS` lines into
`experiments/panel_genomes.json`. Nine hundred and thirty-four records cannot be read by
hand, and guessing from an organism name is the kind of default this repo keeps paying for.
So the label comes from two external sources joined at FAMILY level:

  taxid -> (NCBI taxonomy nodes.dmp/names.dmp) -> family name
  family name -> (ICTV VMR, CC BY 4.0) -> genome composition -> RNA or DNA

and every step reports what it could NOT label rather than filling it in. A query with no
family, or a family the VMR does not carry, or a family whose VMR rows disagree about
composition, is `unlabelled` and is counted in its own row of every table it touches. The
alternative - dropping it - would silently reshape the panel's composition, which is the
one property the RNA claim rests on.

THE HOMOGENEITY OF THE JOIN IS MEASURED, NOT ASSUMED. A family is only a usable key if its
members agree about composition. The VMR is read per family, the disagreeing families are
named in the manifest, and a query in one of them is `unlabelled`. The retro-transcribing
classes are their own problem and get their own answer rather than being forced into the
binary: `dsDNA-RT` is a DNA genome that replicates through RNA and `ssRNA-RT` the reverse,
so both are labelled `RT` and reported as a third column instead of being assigned to
whichever side would help.
"""
from __future__ import annotations

import argparse
import collections
import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))

import provenance
import public_benchmarks

#: ICTV's `Genome` values, mapped to the axis `results/bench_matched/` reports on. The
#: retro-transcribing classes are NOT forced into the binary; see the module docstring.
COMPOSITION = {
    "dsDNA": "DNA", "ssDNA": "DNA", "ssDNA(+)": "DNA", "ssDNA(-)": "DNA",
    "ssDNA(+/-)": "DNA",
    "ssRNA(+)": "RNA", "ssRNA(-)": "RNA", "ssRNA": "RNA", "dsRNA": "RNA",
    "ssRNA(+/-)": "RNA", "ssRNA(-); ssRNA(+/-)": "RNA",
    "dsDNA-RT": "RT", "ssRNA-RT": "RT",
}


def read_nodes(nodes_dmp: Path) -> tuple[dict[str, str], dict[str, str]]:
    parent, rank = {}, {}
    with nodes_dmp.open() as fh:
        for line in fh:
            f = [x.strip() for x in line.split("|")]
            parent[f[0]], rank[f[0]] = f[1], f[2]
    if not parent:
        raise SystemExit(f"{nodes_dmp} parsed to nothing")
    return parent, rank


def read_names(names_dmp: Path, wanted: set[str]) -> dict[str, str]:
    out = {}
    with names_dmp.open() as fh:
        for line in fh:
            f = [x.strip() for x in line.split("|")]
            if f[0] in wanted and f[3] == "scientific name":
                out[f[0]] = f[1]
    return out


def lineage_family(taxid: str, parent: dict[str, str], rank: dict[str, str]) -> str | None:
    """Walk to rank `family`, or return None. No fallback to order or genus.

    A coarser rank would change what the label MEANS while keeping its name, which is how
    a composition call becomes wrong for a whole clade at once. An unresolved query stays
    unresolved and is counted.
    """
    seen, cur = set(), taxid
    while cur and cur not in seen and cur != "1":
        seen.add(cur)
        if rank.get(cur) == "family":
            return cur
        cur = parent.get(cur)
    return None


def vmr_family_composition(xlsx: Path) -> tuple[dict[str, str], dict]:
    """family -> RNA/DNA/RT from ICTV's own call, with the disagreeing families named."""
    public_benchmarks.dataset("ictv_vmr")  # raises if undeclared
    import openpyxl  # noqa: F401 - named so a missing package reports itself as one
    import pandas as pd
    # The engine is stated rather than inferred. pandas picks an .xlsx reader from
    # whatever is installed, so two containers can read the same VMR through two readers
    # and a cell that one coerces and the other does not becomes a label difference with
    # nothing in the manifest to explain it. Importing openpyxl directly also means a
    # container without it fails saying `openpyxl`, not "missing optional dependency for
    # an engine", which is the error that sends a reader looking at the file.
    sheets = pd.ExcelFile(xlsx, engine="openpyxl").sheet_names
    data = [s for s in sheets if s.lower().startswith("vmr")]
    if len(data) != 1:
        raise SystemExit(f"{xlsx} has {data} candidate data sheets; expected exactly one. "
                         f"The VMR's sheet naming changes between releases and picking "
                         f"the first would silently read the version sheet.")
    df = pd.read_excel(xlsx, sheet_name=data[0], engine="openpyxl")
    for col in ("Family", "Genome"):
        if col not in df.columns:
            raise SystemExit(f"{xlsx} sheet {data[0]!r} has no {col!r} column; columns are "
                             f"{list(df.columns)}")
    per = collections.defaultdict(collections.Counter)
    unknown = collections.Counter()
    for fam, comp in zip(df["Family"], df["Genome"]):
        if not isinstance(fam, str) or not isinstance(comp, str):
            continue
        axis = COMPOSITION.get(comp.strip())
        if axis is None:
            unknown[comp.strip()] += 1
            continue
        per[fam.strip()][axis] += 1
    mapping, mixed = {}, {}
    for fam, counts in per.items():
        if len(counts) == 1:
            mapping[fam] = next(iter(counts))
        else:
            mixed[fam] = dict(counts)
    census = {
        "vmr_sheet": data[0], "vmr_rows": int(len(df)),
        "families_with_one_composition": len(mapping),
        "families_disagreeing": mixed,
        "composition_values_not_in_map": dict(unknown),
        "licence": public_benchmarks.licence("ictv_vmr"),
        "why_family_level": public_benchmarks.dataset("ictv_vmr")["what_it_cannot_support"],
    }
    if not mapping:
        raise SystemExit("the VMR yielded no family -> composition mapping")
    return mapping, census


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--sets", type=Path, required=True)
    ap.add_argument("--out", type=Path, required=True)
    ap.add_argument("--nodes-dmp", type=Path, required=True)
    ap.add_argument("--names-dmp", type=Path, required=True)
    ap.add_argument("--vmr-xlsx", type=Path, required=True)
    ap.add_argument("--seed", type=int, default=1)
    args = ap.parse_args()

    args.out.mkdir(parents=True, exist_ok=True)
    taxids = json.loads((args.sets / "query_taxids.json").read_text())
    lengths = json.loads((args.sets / "query_lengths.json").read_text())
    parent, rank = read_nodes(args.nodes_dmp)
    fam_comp, vmr_census = vmr_family_composition(args.vmr_xlsx)

    fam_of = {acc: lineage_family(tx, parent, rank) for acc, tx in taxids.items() if tx}
    fam_names = read_names(args.names_dmp, {f for f in fam_of.values() if f})

    labels, why = {}, collections.Counter()
    for acc in sorted(taxids):
        famid = fam_of.get(acc)
        famname = fam_names.get(famid) if famid else None
        axis = fam_comp.get(famname) if famname else None
        if axis is None:
            why["no_family" if not famname else "family_not_in_vmr"] += 1
        labels[acc] = {"taxid": taxids.get(acc, ""), "family": famname,
                       "class": axis or "unlabelled", "length_nt": lengths.get(acc)}

    counts = collections.Counter(v["class"] for v in labels.values())
    manifest = {
        "seed": args.seed,
        "queries": len(labels),
        "class_census": dict(counts),
        "unlabelled_reasons": dict(why),
        "families_represented": len({v["family"] for v in labels.values() if v["family"]}),
        "vmr": vmr_census,
        "how_the_label_was_made":
            "taxid -> NCBI taxonomy family -> ICTV VMR genome composition. Neither step "
            "is this repo's judgement, and an unresolved query is counted as `unlabelled` "
            "in every table rather than dropped, because dropping it reshapes the panel's "
            "composition and composition is what the RNA claim rests on.",
        "provenance": provenance.provenance(__file__),
    }
    (args.out / "query_labels.json").write_text(
        json.dumps(labels, indent=0, sort_keys=True) + "\n")
    (args.out / f"labels_s{args.seed}.json").write_text(
        json.dumps(manifest, indent=2, sort_keys=True) + "\n")
    print(json.dumps({k: v for k, v in manifest.items() if k != "provenance"},
                     indent=2, sort_keys=True)[:2500])


if __name__ == "__main__":
    main()
