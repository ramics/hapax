"""Fetch the DNA/RNA panel's genomes and CDS translations from the accessions declared.

WHY THIS IS A COMMITTED SCRIPT AND NOT A SHELL LINE. `experiments/dna_panel.json` declares
forty accessions, their type, family and length, and says the basis is each record's own
GenBank `LOCUS` and `ORGANISM` block read on 2026-12-04. A declaration whose sequences were
fetched by a loose script in a work directory is a declaration with no way back to the
bytes: the first version of this fetch lived in `/home/user/wk/fetch_panel.py` and read its
accession list from a `sel.txt` beside it, so nothing committed named which forty genomes
the run had actually used. This reads the accessions FROM the declaration, which makes the
declaration the single source and the fetch a function of it.

TWO RETTYPES, AND WHY BOTH. `fasta` gives the genome, which is what the ladder mutates.
`fasta_cds_aa` gives the record's own CDS translations, which are what
`dna_arm.py tiers` removes from the index - a held-out index built from proteins this
script did not fetch would be held out of a different panel. The headers it returns are
`>lcl|NC_001417.2_prot_YP_009640124.1_1`, and `opensource_bench_protein_tier` parses the
accession out of that shape; see its note on why splitting on "_" reads "YP" and silently
removes nothing.

IT CHECKS THE COUNT. efetch answers a bad accession with an HTML error that has no `>`
line, so a batch that silently returned nothing would write a short file and the ladder
would be built from fewer genomes than the declaration names. Every accession must come
back with at least one `fasta` record or this raises.
"""
from __future__ import annotations

import argparse
import json
import sys
import time
import urllib.request
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))

import provenance

EFETCH = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi"
#: Small enough that one bad accession does not cost a large batch, and efetch's own
#: guidance is a few hundred; five keeps the retry cheap.
CHUNK = 5
RETRIES = 6


def accessions(declaration: Path) -> list[str]:
    return list(json.loads(declaration.read_text())["genomes"])


def grab(accs: list[str], rettype: str, out: Path) -> int:
    """One rettype for every accession, in chunks, with a retry that raises on exhaustion."""
    parts = []
    for i in range(0, len(accs), CHUNK):
        chunk = accs[i:i + CHUNK]
        url = (f"{EFETCH}?db=nuccore&id={','.join(chunk)}"
               f"&rettype={rettype}&retmode=text")
        last = None
        for _ in range(RETRIES):
            try:
                text = urllib.request.urlopen(url, timeout=300).read().decode()
                last = None
                break
            except Exception as exc:  # noqa: BLE001 - reported, then raised below
                last = exc
                time.sleep(5)
        if last is not None:
            raise SystemExit(f"efetch {rettype} failed for {chunk}: {last}")
        parts.append(text.strip() + "\n")
        time.sleep(0.5)
    out.write_text("".join(parts))
    return sum(1 for line in out.read_text().splitlines() if line.startswith(">"))


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--declaration", type=Path,
                    default=Path(__file__).resolve().parent / "dna_panel.json")
    ap.add_argument("--out-genomes", type=Path, required=True)
    ap.add_argument("--out-cds-aa", type=Path, required=True)
    ap.add_argument("--manifest", type=Path, default=None)
    args = ap.parse_args()

    accs = accessions(args.declaration)
    genomes = grab(accs, "fasta", args.out_genomes)
    if genomes < len(accs):
        raise SystemExit(f"{genomes} genome records for {len(accs)} accessions: efetch "
                         f"answers a bad accession with HTML that has no '>' line")
    proteins = grab(accs, "fasta_cds_aa", args.out_cds_aa)
    if proteins == 0:
        raise SystemExit("no CDS translations, so the held-out index would remove nothing")
    manifest = {"accessions": len(accs), "genome_records": genomes,
                "cds_aa_records": proteins,
                "declaration_sha256": provenance._sha(args.declaration),
                "provenance": provenance.provenance(__file__)}
    print(json.dumps(manifest, indent=2, sort_keys=True))
    if args.manifest:
        args.manifest.write_text(json.dumps(manifest, indent=2, sort_keys=True) + "\n")


if __name__ == "__main__":
    main()
