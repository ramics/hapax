"""The cascade's own protein tier, re-run over the benchmark's arms so it has a column.

WHY THIS EXISTS. Imo's instruction for the benchmark was to use the same denominator across
tools, and the cascade's committed numbers cannot supply one: they come from a production
run over the real library, with no shuffled arm at contig level, no divergence ladder, and
no run over the withheld genome at this stage's operating point. Comparing a tool measured
on five arms against a cascade measured on one would put every difference between them in
whichever arm the reader happened to look at.

WHAT THIS IS AND IS NOT. It is tier 1's protein route only - DIAMOND blastx against the
722,823 RefSeq viral proteins, best bitscore per contig, called at the production run's own
`--operating-bitscore 50.0` - which is the route that produced 5,804 of the production run's
20,738 identifications and the only one of the three that answers "viral" rather than
"named". It is NOT the cascade: Kraken2's 16 GB database and the SILVA minimap2 index are
33 GB that this container does not hold, so the rRNA and taxonomic routes are absent here
and the whole-cascade figures stay as `results/prod_SRR34217566/` reports them. A column
from this script is therefore labelled `protein_tier`, never `hapax`.

THE SAME INDEX, CHECKED. `viral.1.protein.faa.gz` from the RefSeq viral release holds
722,823 sequences, which is the count `results/family_sort/` and `results/known_positive/`
both record for the index the production run searched. The other three parts of that
release path do not exist and answer with an HTML 404 that `gzip` rejects - worth knowing,
because a loop that fetched four parts and counted the sequences in whichever ones parsed
would have built a different index and said nothing.
"""
from __future__ import annotations

import argparse
import json
import re
import subprocess
import sys
import time
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))

import provenance
import search_hits

#: The production run's own contig-level floor, `classify_contigs.py --operating-bitscore`.
#: Not retyped as a bare 50 anywhere below: the operating point belongs in the manifest.
OPERATING_BITSCORE = 50.0


def self_removed_fasta(index_fa: Path, panel_cds_aa: Path, out_fa: Path) -> dict:
    """The viral index with the ladder's own genomes' proteins taken out of it.

    WHY THIS ARM EXISTS AND WHY IT IS NOT OPTIONAL. The ladder is built from published
    RefSeq genomes, and the index this stage searches IS RefSeq viral, so without removal
    the ladder asks a homology search to re-find a mutated copy of something it holds. It
    reads 100% down to 30% divergence that way, which is a measurement of the index
    containing the answer - the same thing `results/` already records as "score ordering
    tracks database proximity", arriving from the other direction and flattering this
    repo's own stage instead of someone else's.

    WHAT IS REMOVED: every protein whose accession appears in the panel genomes' own CDS
    translations, plus every protein whose sequence is byte-identical to one of them, which
    catches the same protein deposited under a second accession.

    WHAT IS NOT: congeners. A different species of the same genus stays in the index, so
    this arm is "the genome itself is not in the database", not "nothing related is". That
    is the honest version of the claim, and it is stated rather than quietly implied -
    and no equivalent removal exists for geNomad's family-level markers or for Jaeger's
    weights, so the comparison between tools is the SHAPE of each curve, with this arm
    saying how much of the protein tier's curve was its own index.
    """
    panel_accs, panel_seqs = set(), set()
    name, buf = None, []
    for line in panel_cds_aa.read_text().splitlines():
        if line.startswith(">"):
            if name:
                panel_seqs.add("".join(buf))
            name, buf = line, []
            # `>lcl|NC_001417.2_prot_YP_009640124.1_1 [gene=mat] ...`: the accession is
            # everything between `_prot_` and the trailing CDS ordinal, and it contains
            # underscores of its own. Splitting on "_" and taking the first field yields
            # "YP", which matches nothing and leaves the channel reading as a control that
            # removed something when it removed nothing.
            match = re.search(r"_prot_(.+)_\d+$", line.split()[0])
            if match:
                panel_accs.add(match.group(1))
        else:
            buf.append(line.strip())
    if name:
        panel_seqs.add("".join(buf))
    if not panel_accs or not panel_seqs:
        raise SystemExit(f"{panel_cds_aa} yielded no panel proteins; the removal would be "
                         f"a no-op that reads as a control")

    import gzip
    opener = gzip.open if str(index_fa).endswith(".gz") else open
    kept = dropped = 0
    with opener(index_fa, "rt") as fh, out_fa.open("w") as out:
        header, seq = None, []

        def flush():
            nonlocal kept, dropped
            if header is None:
                return
            acc = header[1:].split()[0]
            body = "".join(seq)
            if acc in panel_accs or body in panel_seqs:
                dropped += 1
                return
            out.write(f"{header}\n{body}\n")
            kept += 1

        for line in fh:
            line = line.rstrip("\n")
            if line.startswith(">"):
                flush()
                header, seq = line, []
            else:
                seq.append(line.strip())
        flush()
    if dropped == 0:
        raise SystemExit("no proteins were removed, so this is not a held-out index")
    return {"panel_accessions": len(panel_accs), "panel_sequences": len(panel_seqs),
            "kept": kept, "dropped": dropped}


def run_arm(diamond: Path, db: Path, fa: Path, out: Path, threads: int) -> dict:
    """One DIAMOND blastx, with the production stage's flags and nothing else added."""
    t0 = time.time()
    cmd = [str(diamond), "blastx", "--db", str(db), "--query", str(fa), "--out", str(out),
           *search_hits.outfmt_args(diamond=True),
           "--evalue", "10", "--sensitive", "--quiet", "--threads", str(threads)]
    subprocess.run(cmd, check=True)
    rows = search_hits.read_hits(out, program="diamond_blastx")
    best: dict[str, float] = {}
    for row in rows:
        q = row["qseqid"]
        if row["bitscore"] > best.get(q, float("-inf")):
            best[q] = row["bitscore"]
    called = sorted(q for q, b in best.items() if b >= OPERATING_BITSCORE)
    return {"fasta": str(fa), "hits": len(rows), "queries_with_any_hit": len(best),
            "called": len(called), "seconds": round(time.time() - t0, 1),
            "called_ids": called}


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--work", type=Path, required=True)
    ap.add_argument("--out", type=Path, required=True)
    ap.add_argument("--db", type=Path, required=True, help="the viral .dmnd index")
    ap.add_argument("--diamond", type=Path, required=True)
    ap.add_argument("--threads", type=int, default=4)
    ap.add_argument("--seed", type=int, default=1)
    ap.add_argument("--arm", action="append", default=[], metavar="LABEL=PATH",
                    help="an arm to search; repeatable")
    ap.add_argument("--index-fasta", type=Path, default=None,
                    help="the index's own FASTA, needed to build the held-out index")
    ap.add_argument("--panel-cds-aa", type=Path, default=None,
                    help="the ladder genomes' CDS translations to remove from the index")
    args = ap.parse_args()

    args.out.mkdir(parents=True, exist_ok=True)
    manifest = {"seed": args.seed, "operating_bitscore": OPERATING_BITSCORE, "arms": {}}

    if args.panel_cds_aa:
        if not args.index_fasta:
            raise SystemExit("--panel-cds-aa needs --index-fasta to remove them from")
        held = args.out / "viral_self_removed.faa"
        manifest["self_removed_index"] = self_removed_fasta(
            args.index_fasta, args.panel_cds_aa, held)
        db = args.out / "viral_self_removed"
        subprocess.run([str(args.diamond), "makedb", "--in", str(held), "-d", str(db),
                        "--quiet"], check=True)
        args.db = db
        print(json.dumps(manifest["self_removed_index"]), flush=True)
    for spec in args.arm:
        label, path = spec.split("=", 1)
        print(f"=== {label} ===", flush=True)
        res = run_arm(args.diamond, args.db, Path(path),
                      args.out / f"hits_{label}.tsv", args.threads)
        (args.out / f"calls_{label}.txt").write_text(
            "".join(f"{c}\n" for c in res.pop("called_ids")))
        manifest["arms"][label] = res
        print(json.dumps(res), flush=True)
    manifest["provenance"] = provenance.provenance(__file__)
    (args.out / f"protein_tier_s{args.seed}.json").write_text(
        json.dumps(manifest, indent=2, sort_keys=True) + "\n")


if __name__ == "__main__":
    main()
