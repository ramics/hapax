#!/usr/bin/env python3
"""Call genes on a nucleotide arm with pyrodigal-gv, so both sides of a control share one caller.

WHY THIS EXISTS AND WHY IT IS NOT A LINE IN THE RUN SCRIPT. The hallmark instrument's
positive control is VirSorter2's own non-RefSeq dsDNA phage records, which carry no NCBI
accession and therefore no deposited CDS; the plasmid records do carry them. Comparing
`share of phage records with a virion hallmark` against `share of plasmid records with one`
across two different gene callers measures the callers as well as the biology, so this
script produces the caller-matched arm for both. pyrodigal-gv is geNomad's own caller
(`genomad annotate` writes the same proteins), in metagenomic mode and with the viral
genetic-code variants, which is what `-gv` is.

The protein name is `<record>__g<n>`, so a per-record census is the part before the
separator; `plasmid_ambiguity.py` groups on exactly that and a rename here silently turns
every record-level share into a per-protein one.
"""
from __future__ import annotations

import argparse
import json
import sys
import time
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))

import provenance


def read_fasta(path: Path):
    name, buf = None, []
    with path.open() as fh:
        for line in fh:
            if line.startswith(">"):
                if name is not None:
                    yield name, "".join(buf)
                name, buf = line[1:].split()[0], []
            else:
                buf.append(line.strip())
    if name is not None:
        yield name, "".join(buf)


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--fasta", action="append", required=True, metavar="LABEL=PATH")
    ap.add_argument("--out", type=Path, required=True)
    args = ap.parse_args()
    import pyrodigal_gv

    args.out.mkdir(parents=True, exist_ok=True)
    man = {"arms": {}, "engine": f"pyrodigal_gv=={pyrodigal_gv.__version__}"}
    for spec in args.fasta:
        label, path = spec.split("=", 1)
        finder = pyrodigal_gv.ViralGeneFinder(meta=True)
        t0, n, recs = time.time(), 0, 0
        with (args.out / f"{label}.faa").open("w") as out:
            for name, seq in read_fasta(Path(path)):
                recs += 1
                for i, gene in enumerate(finder.find_genes(seq.encode()), 1):
                    out.write(f">{name}__g{i}\n{gene.translate()}\n")
                    n += 1
        if not n:
            raise SystemExit(f"{path} produced no genes; an empty protein FASTA scans "
                             f"cleanly and reads as 'no viral content anywhere'")
        man["arms"][label] = {"records": recs, "proteins": n,
                              "seconds": round(time.time() - t0, 1)}
        print(f"{label}: {recs} records, {n} proteins", flush=True)
    man["provenance"] = provenance.provenance(__file__)
    (args.out / "prodigal.json").write_text(json.dumps(man, indent=2, sort_keys=True) + "\n")


if __name__ == "__main__":
    main()
