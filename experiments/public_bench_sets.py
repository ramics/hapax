#!/usr/bin/env python3
"""Build the arms of the public-benchmark evaluation: a real time split, an external
third-party positive set, real non-viral negatives, and a shuffled null for each.

WHY THIS EXISTS. `results/opensource_bench/` and `results/bench_matched/` rank hapax
against geNomad, VirSorter2 and Jaeger on twelve RefSeq genomes this repo mutated itself
by uniform random substitution. Both reports state the limit in their own words:
*"the ladder is still substitution, not evolution"*, and *"hapax's route is a homology
search against a viral index, so it is answering an easier question ... on sequence drawn
from the database it searches."* Two things were missing and both are data problems, not
analysis problems:

1. **Divergence this repo did not manufacture.** A substitution rate is not evolution: it
   ignores the genetic code, carries no indels and no selection, and past 50% it runs out
   entirely (`results/bench_matched/` §1: at r60 *no* rung sequence aligns to its own
   genome's proteins). Real viruses deposited after a cutoff are divergent in the way
   viruses actually are, and their distance can be measured rather than dialled.
2. **A set somebody else labelled.** Every positive in those reports was chosen here.

WHAT A TIME SPLIT IS, AND THE ONE THING IT CANNOT BE. NCBI publishes a catalogue of every
accession in every past RefSeq release, so hapax's protein index can be rebuilt exactly as
it stood on a past date, and queried with viral genomes deposited after it. That is
prospective for hapax in the strict sense: the index cannot contain the answer because the
answer did not exist. It CANNOT be made symmetric. geNomad's markers, VirSorter2's
classifiers and Jaeger's weights are fixed artefacts that cannot be retrained here, so
every arm either handicaps hapax or flatters it, and the only honest design is to run
three index dates over ONE query set and report the spread:

  * `r238` - the current index, which CONTAINS the query genomes' own proteins. This is the
    condition every number in `results/bench_matched/` was measured under. It is the
    control that must be able to fail: it should read near 100%, and if it does not, the
    harness is broken before any other arm means anything.
  * `r222` (2024-03-09) - postdates all three published tools' databases, so the queries
    are unseen by **all four** tools. The symmetric arm, and the only one where "beats" has
    its ordinary meaning.
  * `r097` (2020-01-09) - three days before VirSorter2's paper downloaded its own RefSeq
    reference set, so hapax's knowledge is time-matched to that tool's and four years
    staler than geNomad's and Jaeger's. The arm that handicaps hapax.

WHY THE QUERY SET IS NOT SUBSAMPLED TO LOOK HARD. Every viral genomic record present in
the current release and absent from the cutoff release is a query, with no filter on
identity, family or composition. Selecting the divergent ones would make the panel harder
and the number meaningless: the identity bin is measured afterwards from the realised
alignment, which is the axis, exactly as `results/bench_matched/` §1 labels its rungs.

FRAGMENTS, AND WHY THE BANDS ARE THOSE BANDS. A published genome is not a contig. 1.5, 3,
5, 10 and 20 kb are the bands VirSorter2's own benchmark reports, so a number measured
there is comparable to its published table; 500 nt is added because the discriminating
library's Kraken2-named background has a **median length of 450 nt** and 96.2% of it is
under 1,500 nt (`results/bench_matched/` §5), and three of the four tools decline to look
there. One fragment per sequence per band per seed, start drawn uniformly, so a band is a
sample of the genome and not its first kilobase - a genome's 5' end is not representative
and several of these viruses carry their most conserved gene there.
"""
from __future__ import annotations

import argparse
import gzip
import json
import random
import sys
import tarfile
import time
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))

import provenance
import public_benchmarks
import shuffle_control

#: The fragment length bands. The first five are VirSorter2's own published bands, so a
#: number at those lengths is comparable to its deposited table; 500 is this library's
#: reality (median contig 450 nt) and is where three of the four tools abstain.
BANDS = (500, 1500, 3000, 5000, 10000, 20000)

#: Accession prefixes in the RefSeq viral release. Genomic records are what a query is;
#: protein records are what the index holds. Read off the release catalogue rather than
#: assumed: release 222's viral directory holds NC_, AC_ (genomic) and YP_, NP_, AP_
#: (protein) and nothing else.
GENOMIC_PREFIXES = ("NC_", "AC_")
PROTEIN_PREFIXES = ("YP_", "NP_", "AP_")


def read_catalog(path: Path) -> tuple[set[str], set[str], dict[str, str]]:
    """One release's viral accessions, split into genomic and protein, plus taxids.

    The catalogue is tab-separated as `accession.version, taxid, organism, length` after
    `public_bench_fetch.sh` has filtered it to the viral directory. Versions are stripped:
    a record whose version was bumped between releases is the same record, and treating
    `NC_001417.2` as new because the cutoff release held `NC_001417.1` would invent a
    query out of a curation edit.
    """
    genomic, protein, taxid = set(), set(), {}
    with path.open() as fh:
        for line in fh:
            parts = line.rstrip("\n").split("\t")
            acc = parts[0].rsplit(".", 1)[0]
            if acc.startswith(GENOMIC_PREFIXES):
                genomic.add(acc)
                if len(parts) > 1:
                    taxid[acc] = parts[1]
            elif acc.startswith(PROTEIN_PREFIXES):
                protein.add(acc)
    if not genomic or not protein:
        raise SystemExit(
            f"{path} yielded {len(genomic)} genomic and {len(protein)} protein "
            f"accessions; one of them is zero, so the filter or the prefixes are wrong "
            f"and every downstream set would be empty while looking built")
    return genomic, protein, taxid


def truncate_index(index_fa: Path, keep_accessions: set[str], out_fa: Path) -> dict:
    """hapax's protein index as of a past release: the accessions that release held.

    WHAT IS REMOVED AND WHY IT IS NOT ALSO A SEQUENCE-IDENTITY REMOVAL. Only the accession
    is tested. `results/opensource_bench/`'s held-out-index arm additionally drops any
    protein whose sequence is byte-identical to a panel protein, because there the question
    was *is this genome in the database* and the same protein can be deposited twice. Here
    the question is different and the extra removal would be wrong: if a sequence
    identical to a 2025 virus's protein was genuinely public in 2024 under another
    accession, then a 2024 search genuinely would have found it, and removing it would
    manufacture a harder past than the one that existed. A time split's content is the
    date and nothing else.
    """
    opener = gzip.open if str(index_fa).endswith(".gz") else open
    kept = dropped = 0
    with opener(index_fa, "rt") as fh, out_fa.open("w") as out:
        header, seq = None, []

        def flush():
            nonlocal kept, dropped
            if header is None:
                return
            acc = header[1:].split()[0].rsplit(".", 1)[0]
            if acc in keep_accessions:
                out.write(f"{header}\n{''.join(seq)}\n")
                kept += 1
            else:
                dropped += 1

        for line in fh:
            line = line.rstrip("\n")
            if line.startswith(">"):
                flush()
                header, seq = line, []
            else:
                seq.append(line.strip())
        flush()
    if dropped == 0:
        raise SystemExit(
            f"{out_fa}: nothing was removed, so this is not a truncated index. Either the "
            f"catalogue is the current release or the accession spellings disagree.")
    if kept == 0:
        raise SystemExit(f"{out_fa}: everything was removed; the accession set is wrong")
    return {"kept": kept, "dropped": dropped,
            "catalog_protein_accessions": len(keep_accessions)}


def read_fasta(path: Path):
    """Streaming (header, sequence) pairs, gzipped or plain."""
    opener = gzip.open if str(path).endswith(".gz") else open
    with opener(path, "rt") as fh:
        header, seq = None, []
        for line in fh:
            line = line.rstrip("\n")
            if line.startswith(">"):
                if header is not None:
                    yield header, "".join(seq)
                header, seq = line[1:], []
            else:
                seq.append(line.strip())
        if header is not None:
            yield header, "".join(seq)


def select_genomic(genomic_fa: Path, wanted: set[str], out_fa: Path) -> dict:
    """The query genomes' own nucleotide sequence, from the release this repo already holds.

    No efetch: the current release's `viral.1.1.genomic.fna.gz` contains every record the
    current catalogue lists, so the query set is a subset of a file whose provenance is
    already recorded. A wanted accession the file does not carry is counted and named
    rather than silently dropped, because a query set smaller than its own census is the
    shape of a bug that reads as a result.
    """
    found, lengths = {}, {}
    with out_fa.open("w") as out:
        for header, seq in read_fasta(genomic_fa):
            acc = header.split()[0].rsplit(".", 1)[0]
            if acc in wanted and acc not in found:
                out.write(f">{acc} {header.split(' ', 1)[1] if ' ' in header else ''}\n{seq}\n")
                found[acc] = True
                lengths[acc] = len(seq)
    missing = sorted(wanted - set(found))
    return {"wanted": len(wanted), "written": len(found), "missing": len(missing),
            "missing_examples": missing[:10], "lengths": lengths}


def fragment(seqs: dict[str, str], band: int, rng: random.Random) -> dict[str, str]:
    """One fragment of `band` nt per sequence, start uniform; sequences shorter are kept whole.

    A sequence shorter than the band is emitted whole and LABELLED as such in its name, so
    a band's denominator is never quietly a mixture of fragments and whole genomes. Several
    of these records are segments of 1-2 kb, which is exactly the population the 500 nt
    band exists for and exactly the population that would corrupt the 20 kb one.
    """
    out = {}
    for name, seq in seqs.items():
        if len(seq) <= band:
            out[f"{name}|b{band}|whole{len(seq)}"] = seq
        else:
            start = rng.randrange(0, len(seq) - band + 1)
            out[f"{name}|b{band}|{start}"] = seq[start:start + band]
    return out


def write_fasta(seqs: dict[str, str], path: Path) -> int:
    with path.open("w") as out:
        for name, seq in seqs.items():
            out.write(f">{name}\n{seq}\n")
    return len(seqs)


def load_nonrefseq(tgz: Path, work: Path) -> dict[str, dict[str, str]]:
    """VirSorter2's deposited non-RefSeq genomes, by the authors' own group folders.

    The group is the directory name the deposit uses (`RNA`, `NCLDV`, `dsDNAphage`,
    `lavidaviridae`), so the label is theirs and not a call made here. `dsDNAphage` is
    1.58 Gbp over 28,513 sequences and is subsampled by the caller; the others are small
    enough to use whole.
    """
    public_benchmarks.dataset("vs2_nonrefseq")  # raises if undeclared
    root = work / "nonrefseq"
    if not root.exists():
        root.mkdir(parents=True)
        with tarfile.open(tgz) as tf:
            tf.extractall(root, filter="data")
    groups: dict[str, dict[str, str]] = {}
    for d in sorted((root / "non-refseq-genomes").iterdir()):
        if not d.is_dir():
            continue
        seqs: dict[str, str] = {}
        for fa in sorted(d.rglob("*.fna.gz")) + sorted(d.rglob("*.fna")):
            for header, seq in read_fasta(fa):
                seqs[header.split()[0]] = seq
        groups[d.name] = seqs
    if not groups:
        raise SystemExit(f"{tgz} unpacked to no group directories")
    return groups


def subsample(seqs: dict[str, str], n: int, rng: random.Random,
              min_len: int = 0) -> dict[str, str]:
    """A seeded sample, after an explicit length floor. Both are recorded by the caller."""
    pool = sorted(k for k, v in seqs.items() if len(v) >= min_len)
    if len(pool) <= n:
        return {k: seqs[k] for k in pool}
    return {k: seqs[k] for k in rng.sample(pool, n)}


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--work", type=Path, required=True, help="where the fetched inputs are")
    ap.add_argument("--out", type=Path, required=True)
    ap.add_argument("--seed", type=int, default=1)
    ap.add_argument("--index-fasta", type=Path, required=True,
                    help="viral.1.protein.faa.gz, the index hapax searches")
    ap.add_argument("--genomic-fasta", type=Path, required=True,
                    help="viral.1.1.genomic.fna.gz, where the query genomes come from")
    ap.add_argument("--catalog", action="append", default=[], metavar="REL=PATH",
                    help="a filtered release catalogue; repeatable. The LAST one is the "
                         "current release and defines the query set.")
    ap.add_argument("--nonrefseq-tgz", type=Path, default=None)
    ap.add_argument("--plasmid-fna", type=Path, default=None)
    ap.add_argument("--dsdnaphage-sample", type=int, default=400,
                    help="dsDNAphage is 1.58 Gbp; this many sequences are sampled")
    ap.add_argument("--plasmid-sample", type=int, default=1000)
    ap.add_argument("--bands", type=int, nargs="*", default=list(BANDS))
    args = ap.parse_args()

    t0 = time.time()
    args.out.mkdir(parents=True, exist_ok=True)
    arms = args.out / "arms"
    arms.mkdir(exist_ok=True)
    rng = random.Random(args.seed)
    manifest: dict = {"seed": args.seed, "bands": args.bands,
                      "asymmetry": public_benchmarks.asymmetry(),
                      "datasets": {}, "arms": {}, "indexes": {}}

    # ---- the release catalogues, and the query set they define -----------------------
    if len(args.catalog) < 2:
        raise SystemExit("--catalog is needed at least twice: a cutoff and the current "
                         "release. One catalogue cannot define a time split.")
    cats = {}
    for spec in args.catalog:
        rel, path = spec.split("=", 1)
        g, p, tx = read_catalog(Path(path))
        cats[rel] = {"genomic": g, "protein": p, "taxid": tx}
        manifest["datasets"][f"refseq_release_{rel}"] = {
            "genomic_records": len(g), "protein_records": len(p),
            "why_this_release": public_benchmarks.release_used(rel)}
    current = args.catalog[-1].split("=", 1)[0]
    manifest["current_release"] = current
    manifest["licences"] = {
        name: public_benchmarks.licence(name)
        for name in ("refseq_release_catalogs", "ictv_vmr", "vs2_nonrefseq",
                     "vs2_plasmids", "vs2_published_table")}

    cutoffs = [r for r in cats if r != current]
    # The query set is defined by the SYMMETRIC cutoff - the latest one that still
    # predates every published tool's database - because that is the arm whose number is
    # read as a comparison. The other cutoffs reuse the same queries, so the three index
    # dates differ in the index and in nothing else.
    symmetric = max(cutoffs, key=lambda r: int(r))
    new_since = sorted(cats[current]["genomic"] - cats[symmetric]["genomic"])
    manifest["query_set"] = {
        "defined_as": f"viral genomic records in release {current} and not in release "
                      f"{symmetric}",
        "why_this_cutoff": public_benchmarks.release_used(symmetric),
        "count": len(new_since)}
    if not new_since:
        raise SystemExit("no records are new since the cutoff; the split is empty")

    sel = select_genomic(args.genomic_fasta, set(new_since), args.out / "queries.fna")
    manifest["query_set"]["selection"] = {k: v for k, v in sel.items() if k != "lengths"}
    (args.out / "query_lengths.json").write_text(
        json.dumps(sel["lengths"], indent=0, sort_keys=True) + "\n")
    (args.out / "query_taxids.json").write_text(json.dumps(
        {a: cats[current]["taxid"].get(a, "") for a in new_since},
        indent=0, sort_keys=True) + "\n")
    queries = dict(read_fasta(args.out / "queries.fna"))
    queries = {h.split()[0]: s for h, s in queries.items()}

    # ---- the three indexes: same file, three dates ------------------------------------
    for rel in cutoffs:
        out_fa = args.out / f"index_r{rel}.faa"
        manifest["indexes"][f"r{rel}"] = truncate_index(
            args.index_fasta, cats[rel]["protein"], out_fa)
        manifest["indexes"][f"r{rel}"]["why_this_release"] = \
            public_benchmarks.release_used(rel)
        manifest["indexes"][f"r{rel}"]["fasta"] = str(out_fa)
    manifest["indexes"][f"r{current}"] = {
        "fasta": str(args.index_fasta), "kept": len(cats[current]["protein"]),
        "dropped": 0,
        "why_this_release": public_benchmarks.release_used(current),
        "what_it_is": "the untruncated index, which CONTAINS the query genomes' own "
                      "proteins. The control that must be able to fail: it should read "
                      "near 100%, and a low number here means the harness is wrong "
                      "before any other arm can be read."}

    # ---- arms: the time-split queries at each band, plus a shuffled twin --------------
    def emit(label: str, seqs: dict[str, str], note: str, leak: list[str]) -> None:
        n = write_fasta(seqs, arms / f"{label}.fna")
        bp = sum(len(s) for s in seqs.values())
        manifest["arms"][label] = {"sequences": n, "bp": bp, "note": note, "leak": leak}
        res = shuffle_control.shuffle_arm(seqs, random.Random(args.seed + 7),
                                          kind="dinuc")
        shuffled = res["shuffled"]
        m = write_fasta(shuffled, arms / f"{label}_shuffled.fna")
        manifest["arms"][f"{label}_shuffled"] = {
            "sequences": m, "bp": sum(len(s) for s in shuffled.values()),
            "note": f"dinucleotide-shuffled twin of {label}, from "
                    f"experiments/shuffle_control.py (imported, never reimplemented)",
            # The drop census is not decoration. On Berlin, 2.85% of contigs falling
            # through a broken shuffle supplied 304 of 304 of a null's significant hits,
            # so a null's call count has to be read against how many sequences the
            # shuffle actually shuffled.
            "shuffle_census": res["census"], "leak": []}

    emit("timesplit_whole", queries,
         f"the {len(queries)} viral genomic records new since release {symmetric}, whole",
         ["clean_for_published_tools"])
    for band in args.bands:
        emit(f"timesplit_b{band}", fragment(queries, band, rng),
             f"one {band} nt fragment per new record, start uniform",
             ["clean_for_published_tools"])

    # ---- the external third-party positive set ---------------------------------------
    if args.nonrefseq_tgz:
        groups = load_nonrefseq(args.nonrefseq_tgz, args.work)
        manifest["datasets"]["vs2_nonrefseq"] = {
            "licence": public_benchmarks.licence("vs2_nonrefseq"),
            "leak": public_benchmarks.leak("vs2_nonrefseq"),
            "census": {g: {"sequences": len(s), "bp": sum(map(len, s.values()))}
                       for g, s in groups.items()}}
        for g, seqs in groups.items():
            if g == "dsDNAphage":
                seqs = subsample(seqs, args.dsdnaphage_sample, rng, min_len=1500)
                note = (f"VirSorter2's own non-RefSeq {g} set, {args.dsdnaphage_sample}-"
                        f"sequence seeded sample of 28,513 after a 1,500 nt floor")
            else:
                note = f"VirSorter2's own non-RefSeq {g} set, whole"
            emit(f"nonrefseq_{g}", seqs, note, public_benchmarks.leak("vs2_nonrefseq"))
            # The published table reports 1.5, 3 and 5 kb for the non-RefSeq groups, so
            # those bands are built for every group that has sequence long enough.
            for band in (1500, 3000, 5000):
                frags = fragment({k: v for k, v in seqs.items() if len(v) >= band},
                                 band, rng)
                if frags:
                    emit(f"nonrefseq_{g}_b{band}", frags,
                         f"{note}; one {band} nt fragment per sequence at or above {band} nt",
                         public_benchmarks.leak("vs2_nonrefseq"))

    # ---- real non-viral negatives ----------------------------------------------------
    if args.plasmid_fna:
        plasmids = {h.split()[0]: s for h, s in read_fasta(args.plasmid_fna)}
        manifest["datasets"]["vs2_plasmids"] = {
            "licence": public_benchmarks.licence("vs2_plasmids"),
            "leak": public_benchmarks.leak("vs2_plasmids"),
            "census": {"sequences": len(plasmids),
                       "bp": sum(map(len, plasmids.values()))}}
        sample = subsample(plasmids, args.plasmid_sample, rng)
        emit("neg_plasmid", sample,
             f"{len(sample)}-sequence seeded sample of VirSorter2's own plasmid negative "
             f"set, whole sequences", public_benchmarks.leak("vs2_plasmids"))
        for band in (500, 1500, 5000):
            frags = fragment({k: v for k, v in sample.items() if len(v) >= band},
                             band, rng)
            if frags:
                emit(f"neg_plasmid_b{band}", frags,
                     f"one {band} nt fragment per sampled plasmid at or above {band} nt",
                     public_benchmarks.leak("vs2_plasmids"))

    manifest["seconds"] = round(time.time() - t0, 1)
    manifest["provenance"] = provenance.provenance(__file__)
    (args.out / f"sets_s{args.seed}.json").write_text(
        json.dumps(manifest, indent=2, sort_keys=True) + "\n")
    print(json.dumps({k: v for k, v in manifest.items()
                      if k in ("query_set", "indexes", "seconds")},
                     indent=2, sort_keys=True, default=str))
    print(f"{len(manifest['arms'])} arms written to {arms}")


if __name__ == "__main__":
    main()
