#!/usr/bin/env python3
"""Build a plasmid-protein competitor index from the RefSeq plasmid release's GenBank files.

WHY THIS EXISTS AT ALL. `results/public_bench/` measures hapax calling 18.9% of real
plasmid fragments viral where geNomad calls 0.6%. The region contest asks one question -
*does a CELLULAR protein explain this region better than the viral one* - and its
comparator is Swiss-Prot's non-viral half: 558k curated, reviewed, model-organism-weighted
entries. A plasmid's genes are neither viral nor chromosomal-cellular. Mobilisation
relaxases, conjugation machinery, replication initiators, partition systems, transposases
and the enormous mass of plasmid hypothetical proteins are thinly covered by a reviewed
protein database and thickly covered by RefSeq's phage genomes, because phages and plasmids
are the same mobile gene pool. So the contest is asked a question whose correct answer is
"neither", and it answers "viral" because that is the only index that was offered.

That is a CONTENT gap, measured the same way `results/archaeal_gap/` measured one: the gate
is a barrier given the subject the index offered.

WHY NOT THE PROTEIN FILES. `plasmid.*.protein.faa.gz` exists for 2 of the release's 11
parts and holds 140 KB. The release's plasmid proteins live as `/translation` qualifiers
inside `plasmid.N.genomic.gbff.gz`, so they are parsed out of those, streamed and never
stored compressed-whole: 3.2 GB of gzip in, one FASTA out.

WHAT THIS IS NOT. It is not the wider cellular comparator SPEC §11.25 killed. That arm
widened the *cellular* side 60-fold to UniRef50 and lost retention at every rung because
UniRef50 holds the cellular homologues of viral polymerases and helicases. This adds one
narrow, named class - the mobile gene pool plasmids carry - and its risk runs the other
way: a phage-plasmid's genes ARE phage genes, so this index can refuse real phages. That
risk is what the positive arms in `experiments/plasmid_calls.json` measure, and it is
declared there before the arm was run.

DEDUPLICATION IS BY EXACT SEQUENCE, and the census says how much it removed. The release
holds the same resistance cassette and the same RepA thousands of times over; a comparator
does not get better for holding a protein twice, and DIAMOND's E-value does get worse,
because the database size it divides by is the one it was built from.
"""
from __future__ import annotations

import argparse
import gzip
import hashlib
import json
import re
import sys
import time
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))

import provenance

PRODUCT = re.compile(r'/product="([^"]*)"?')
PROTID = re.compile(r'/protein_id="([^"]*)"')


def parse_gbff(fh, out, seen: set[bytes], census: dict, *,
               only_records: set[str] | None = None,
               exclude: set[bytes] | None = None) -> None:
    """Emit one FASTA record per CDS /translation, skipping sequences already written.

    A hand-written qualifier parser rather than Biopython's, for one reason: the GenBank
    parser builds a record object per plasmid and these files hold millions, and what is
    wanted here is three strings per CDS. The qualifier continuation rule is the whole of
    the format that matters - a qualifier value runs until a line ending in `"` - and it is
    applied to /translation and /product identically.
    """
    product = protid = None
    translation: list[str] | None = None
    in_cds = False
    record: str | None = None
    for line in fh:
        if line.startswith("VERSION "):
            # The record this CDS belongs to, which is what a HOLDOUT is defined over. A
            # protein_id cannot carry that: dedup by sequence means the same protein can be
            # written under whichever record reached it first, so excluding a record's
            # proteins by accession would leave the identical residues in under another name.
            record = line.split()[1] if len(line.split()) > 1 else None
            in_cds = False
            continue
        if only_records is not None and (record is None or record not in only_records):
            continue
        if line.startswith("     CDS "):
            in_cds, product, protid, translation = True, None, None, None
            continue
        if line.startswith("     ") and not line.startswith("          ") and in_cds:
            # another feature key at the same indent: the CDS is over
            in_cds = False
        if not in_cds:
            continue
        s = line.strip()
        if s.startswith("/product="):
            m = PRODUCT.search(s)
            product = m.group(1) if m else None
        elif s.startswith("/protein_id="):
            m = PROTID.search(s)
            protid = m.group(1) if m else None
        elif s.startswith("/translation="):
            translation = [s[len('/translation="'):].rstrip('"')]
            if not s.endswith('"') or s == '/translation="':
                for cont in fh:
                    c = cont.strip()
                    translation.append(c.rstrip('"'))
                    if c.endswith('"'):
                        break
            seq = "".join(translation).replace(" ", "")
            census["cds_with_translation"] += 1
            if not seq:
                census["empty_translation"] += 1
                continue
            h = hashlib.sha256(seq.encode()).digest()
            if exclude is not None and h in exclude:
                census["excluded_by_holdout"] += 1
                continue
            if h in seen:
                census["duplicate_sequence"] += 1
                continue
            seen.add(h)
            name = protid or f"plasmid_cds_{census['written']}"
            out.write(f">{name} {product or 'no /product'}\n")
            for i in range(0, len(seq), 60):
                out.write(seq[i:i + 60] + "\n")
            census["written"] += 1
            in_cds = False


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--gbff", action="append", type=Path, default=[], required=True,
                    help="plasmid.N.genomic.gbff.gz, repeatable")
    ap.add_argument("--out", type=Path, required=True)
    ap.add_argument("--census", type=Path, required=True)
    ap.add_argument("--only-records", type=Path, default=None,
                    help="one accession.version per line: emit only these records' CDS. "
                         "How the holdout set of a sampled negative arm is built.")
    ap.add_argument("--exclude-fasta", type=Path, default=None,
                    help="a FASTA whose exact sequences are withheld, by sha256 of the "
                         "residues. The other half of the holdout: the comparator with the "
                         "negative arm's own records' proteins removed.")
    args = ap.parse_args()

    t0 = time.time()
    census = {"cds_with_translation": 0, "duplicate_sequence": 0, "written": 0,
              "empty_translation": 0, "excluded_by_holdout": 0,
              "parts": [str(p) for p in args.gbff]}
    only = None
    if args.only_records:
        only = {l.strip() for l in args.only_records.open() if l.strip()}
        census["only_records"] = {"path": str(args.only_records), "accessions": len(only)}
        if not only:
            raise SystemExit(f"{args.only_records} is empty: --only-records would emit "
                             f"nothing and read as a release with no plasmid in it")
    exclude = None
    if args.exclude_fasta:
        exclude = set()
        seq: list[str] = []
        for line in args.exclude_fasta.open():
            if line.startswith(">"):
                if seq:
                    exclude.add(hashlib.sha256("".join(seq).encode()).digest())
                seq = []
            else:
                seq.append(line.strip())
        if seq:
            exclude.add(hashlib.sha256("".join(seq).encode()).digest())
        census["exclude_fasta"] = {"path": str(args.exclude_fasta),
                                   "distinct_sequences_withheld": len(exclude)}
        if not exclude:
            raise SystemExit(
                f"{args.exclude_fasta} holds no sequence, so the holdout comparator would "
                f"be the full comparator under a different name - the exact failure that "
                f"makes a leak look like a result")
    seen: set[bytes] = set()
    with args.out.open("w") as out:
        for part in args.gbff:
            before = census["written"]
            with gzip.open(part, "rt") as fh:
                parse_gbff(fh, out, seen, census, only_records=only, exclude=exclude)
            print(f"{part.name}: +{census['written'] - before} "
                  f"({census['written']} written, {census['duplicate_sequence']} dup)",
                  flush=True)
    if census["written"] == 0:
        raise SystemExit(
            f"no /translation was parsed out of {[str(p) for p in args.gbff]}: an empty "
            f"comparator searches cleanly and reads as 'this arm removed nothing', which is "
            f"the same output as the arm working")
    census["seconds"] = round(time.time() - t0, 1)
    census["provenance"] = provenance.provenance(__file__)
    args.census.write_text(json.dumps(census, indent=2, sort_keys=True) + "\n")
    print(json.dumps({k: v for k, v in census.items() if k != "provenance"},
                     indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
