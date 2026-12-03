"""Re-derive the unidentified pile against the protein indexes the run was asked for.

WHY THIS EXISTS. `results/prod_SRR34217566/run_s1/contig_identification.json` records

    "protein_dbs": ["viral"]

from a run whose config declared `protein = viral.dmnd` AND `sprot = sprot.dmnd`. Two
defects, one on each side of one call, put it there: `prepare.split` handed the stage a
single index while the read-level cascade got the declared pair, and `classify_contigs.py`
then stepped over any declared index absent from disk and reported success. Both are fixed
in the same change as this script; `tests/test_contig_indexes.py` holds them down.

THAT WORD DEFINES EVERYTHING DOWNSTREAM. The pile is 24,442 contigs of 45,180 and is the
entire subject of tiers 2 and 3. `results/family_sort/` reads 81.74% of its genes into a
curated Pfam family, with the largest single block 435 genes in 45 RIBOSOMAL-PROTEIN
families -- which is what a pile defined by failing a search against RefSeq *viral*
proteins should look like, and is not a property of the sample. So the headline family
number is a number about this configuration, not about the water, until the pile is
re-derived against a cellular protein reference. That is what this script does.

WHY IT IS NOT A RE-RUN OF THE WHOLE STAGE, AND WHY THAT IS EXACT RATHER THAN AN
APPROXIMATION. A contig is identified if EITHER the nucleotide route (Kraken2, SILVA) or
the protein route reaches it, so the identified set is a union over routes and adding an
index can only move contigs from unidentified to identified. The nucleotide routes'
verdicts for this assembly are committed per contig in `removal_evidence.tsv`, and the
16 GB Kraken2 database is not on this machine. So the new pile is the committed pile minus
whatever the added index reaches, and no re-run of the nucleotide tiers could change that
by one contig. What this script therefore CANNOT say is anything about the 20,738 contigs
already identified: its denominator is the pile.

THE OPERATING POINT IS THE PRODUCTION ONE, AND THE SWEEP IS WHY THAT IS READABLE. DIAMOND
blastx, `--sensitive`, `--max-target-seqs 1`, `--evalue 10`, and a contig counts as
identified at `--operating-bitscore` 50 -- the same call `classify_contigs.py` makes, with
the same nine columns. The bitscore sweep is reported beside it because thresholds dominate
database size here by an order of magnitude: the production run's own viral sweep moves
from 33.2% to 5.5% of the assembly across 30 to 100 bits.

THE CONTROL, AND WHAT IT CAN AND CANNOT SAY. A dinucleotide-shuffled arm of the same
contigs goes through the same search, from `shuffle_control.shuffle_arm` -- imported, never
reimplemented, because a hand-rolled shuffle that fell back to returning its input supplied
304 of 304 of a null's significant hits here. It says what this search reads on sequence
carrying no information. It is NOT a bias statement: Swiss-Prot is overwhelmingly cellular,
so the direction of the bias on REAL sequence is that a bacterial genome fragment will
legitimately match it, and no shuffle removes that. That bias is the POINT here -- removing
identifiable cellular sequence is what tier 1 is for -- so it is named rather than
controlled: what this script reports is how much of the pile is cellular protein the run
never asked Swiss-Prot about, and the subject census is there so a reader can see what
kind of thing it was.

WHAT IT REFUSES. It refuses to run without an index it was given (`loud.Preflight`), and
it records "searched, zero hits" as a count beside a query count rather than as a blank
(`loud.Consulted`): an index that silently did not run and an index that found nothing look
identical in an output, which is the failure this whole file is about.

Usage:
  python3 -I experiments/redefine_pile.py --seed 1 \
      --contigs results/prod_SRR34217566/sample_contigs.fa.gz \
      --pile results/prod_SRR34217566/run_s1/contigs.jsonl \
      --dmnd data/db/prot/sprot.dmnd \
      --diamond-bin data/bin/diamond \
      --work work/redefine_pile --out results/redefine_pile --tag s1
"""
from __future__ import annotations

import argparse
import collections
import gzip
import json
import random
import re
import statistics as st
import sys
import time
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))

import loud
import provenance
import search_hits
from shuffle_control import shuffle_arm

ROOT = Path(__file__).resolve().parents[1]

#: SPAdes/MEGAHIT contig names carry length and k-mer coverage.
HEADER = re.compile(r"length_(\d+)_cov_([0-9.]+)")

#: The nine columns `classify_contigs.py` asks DIAMOND for, in its order. Identity alone
#: flatters towards "familiar", so the coverage columns travel with it: a distance without
#: a coverage is not reportable (SPEC 2.1(i)).
COLUMNS = ("qseqid", "sseqid", "pident", "bitscore", "length", "evalue",
           "qstart", "qend", "qlen")


def read_fasta(path: Path):
    opener = gzip.open if str(path).endswith(".gz") else open
    name, buf = None, []
    with opener(path, "rt") as h:
        for line in h:
            if line.startswith(">"):
                if name:
                    yield name, "".join(buf)
                name, buf = line[1:].strip(), []
            else:
                buf.append(line.strip())
    if name:
        yield name, "".join(buf)


def describe(names, lens, cov) -> dict:
    """The census `classify_contigs.py` writes, in its shape, so the two are comparable.

    Count AND bases, because the two disagree by a factor of three on this pile's length
    floor and a count alone is the flattering unit.
    """
    if not names:
        return {"contigs": 0, "bases": 0}
    ls = [lens[n] for n in names]
    cs = [cov[n] for n in names if n in cov]
    return {"contigs": len(names), "bases": sum(ls),
            "len_median": st.median(ls), "len_p90": sorted(ls)[int(0.9 * (len(ls) - 1))],
            "len_max": max(ls),
            "cov_median": st.median(cs) if cs else None,
            "frac_over_1000nt": sum(1 for x in ls if x >= 1000) / len(ls),
            "bases_over_1000nt": sum(x for x in ls if x >= 1000) / sum(ls)}


def search(fa: Path, db: Path, tsv: Path, args) -> dict:
    """One DIAMOND blastx pass, as the production stage makes it, best row per query."""
    loud.run_tool([args.diamond_bin, "blastx", "--db", db, "--query", fa, "--out", tsv,
                   "--threads", args.threads,
                   # The command and the parser take the column list from one place, so
                   # the two cannot disagree about which position holds the E-value.
                   *search_hits.outfmt_args(COLUMNS, diamond=True),
                   "--max-target-seqs", "1", "--evalue", "10", "--sensitive", "--quiet"],
                  f"DIAMOND blastx against {db.name}")
    loud.require_output(tsv, f"DIAMOND output for {db.name}", allow_empty=True)
    rows = search_hits.read_hits(tsv, COLUMNS, program="diamond_blastx")
    return search_hits.best_per_query(rows)


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--seed", type=int, default=1)
    ap.add_argument("--contigs", type=Path,
                    default=ROOT / "results/prod_SRR34217566/sample_contigs.fa.gz")
    ap.add_argument("--pile", type=Path,
                    default=ROOT / "results/prod_SRR34217566/run_s1/contigs.jsonl",
                    help="the committed unidentified pile, one JSON object per contig")
    ap.add_argument("--dmnd", type=Path, nargs="+", required=True,
                    help="protein indexes the production run declared and did not consult")
    ap.add_argument("--diamond-bin", type=Path, default=ROOT / "data/bin/diamond")
    ap.add_argument("--operating-bitscore", type=float, default=50.0)
    ap.add_argument("--bitscore-sweep", type=float, nargs="+",
                    default=[30, 40, 50, 60, 80, 100])
    ap.add_argument("--threads", type=int, default=4)
    ap.add_argument("--work", type=Path, default=ROOT / "work/redefine_pile")
    ap.add_argument("--out", type=Path, default=ROOT / "results/redefine_pile")
    ap.add_argument("--tag", default="s1")
    ap.add_argument("--identification", type=Path,
                    default=ROOT / "results/prod_SRR34217566/run_s1/"
                                   "contig_identification.json",
                    help="the committed identification census, read so that the one "
                         "headline this re-derivation DOES move at contig level can be "
                         "restated rather than left for a reader to divide out")
    ap.add_argument("--no-shuffle", action="store_true",
                    help="skip the shuffled arm. For a smoke run only: a committed number "
                         "from this script ships with its null")
    ap.add_argument("--preflight", action="store_true")
    args = ap.parse_args()

    pre = loud.Preflight("redefine_pile.py")
    pre.file(args.contigs, "assembly")
    pre.file(args.pile, "committed unidentified pile")
    pre.exe(args.diamond_bin, "DIAMOND binary")
    for db in args.dmnd:
        pre.file(db, "DIAMOND protein index")
    pre.done(args.preflight)

    args.work.mkdir(parents=True, exist_ok=True)
    args.out.mkdir(parents=True, exist_ok=True)
    t_start = time.perf_counter()
    rng = random.Random(args.seed)
    timings: dict[str, float] = {}
    consulted = loud.Consulted()

    pile_names = [json.loads(line)["contig"] for line in open(args.pile)]
    assembly = dict(read_fasta(args.contigs))
    missing = [n for n in pile_names if n not in assembly]
    if missing:
        raise SystemExit(f"{len(missing)} pile contigs are not in {args.contigs}: the pile "
                         f"and the assembly are from different runs")
    pile = {n: assembly[n] for n in pile_names}
    lens = {n: len(s) for n, s in pile.items()}
    cov = {n: float(m.group(2)) for n in pile if (m := HEADER.search(n))}

    fa = args.work / "pile.fa"
    with open(fa, "w") as h:
        for n, s in pile.items():
            h.write(f">{n}\n{s}\n")

    # ---- the real arm, one index at a time so each one's reach is its own number
    per_index: dict[str, dict] = {}
    best_overall: dict[str, dict] = {}
    for db in args.dmnd:
        t0 = time.perf_counter()
        best = search(fa, db, args.work / f"{db.stem}.tsv", args)
        timings[f"diamond_{db.stem}"] = time.perf_counter() - t0
        hit_at = {f"{b:g}": sum(1 for r in best.values() if r["bitscore"] >= b)
                  for b in args.bitscore_sweep}
        per_index[db.stem] = {
            "queries": len(pile),
            "queries_with_any_row": len(best),
            "identified_at_operating_point": sum(
                1 for r in best.values() if r["bitscore"] >= args.operating_bitscore),
            "bitscore_sweep_contigs": hit_at,
            "bitscore_sweep_frac_of_pile": {k: v / len(pile) for k, v in hit_at.items()},
        }
        consulted.searched("protein index", db, queries=len(pile),
                           hits=per_index[db.stem]["identified_at_operating_point"],
                           operating_bitscore=args.operating_bitscore)
        for q, r in best.items():
            if q not in best_overall or r["bitscore"] > best_overall[q]["bitscore"]:
                best_overall[q] = {**r, "index": db.stem}

    newly = {q: r for q, r in best_overall.items()
             if r["bitscore"] >= args.operating_bitscore}
    remaining = [n for n in pile_names if n not in newly]

    # ---- the shuffled arm, through the identical path
    shuffled_report: dict = {"state": "not run", "why": "--no-shuffle was given"}
    if not args.no_shuffle:
        t0 = time.perf_counter()
        # `shuffle_arm` returns the arm AND its census, and the census is not optional:
        # a dinucleotide walk leaves some sequences invariant (a homopolymer, a short
        # repeat), those are dropped rather than passed through, and a null's hit count is
        # only readable against how many sequences it actually contains.
        arm = shuffle_arm(pile, rng, kind="dinuc")
        shuffled, census = arm["shuffled"], arm["census"]
        sfa = args.work / "pile_shuffled.fa"
        with open(sfa, "w") as h:
            for n, s in shuffled.items():
                h.write(f">{n}\n{s}\n")
        timings["shuffle"] = time.perf_counter() - t0
        shuffled_report = {"state": "searched", "contigs": len(shuffled),
                           "census": census, "by_index": {}}
        for db in args.dmnd:
            t0 = time.perf_counter()
            sbest = search(sfa, db, args.work / f"{db.stem}_shuffled.tsv", args)
            timings[f"diamond_{db.stem}_shuffled"] = time.perf_counter() - t0
            hit_at = {f"{b:g}": sum(1 for r in sbest.values() if r["bitscore"] >= b)
                      for b in args.bitscore_sweep}
            shuffled_report["by_index"][db.stem] = {
                "queries": len(shuffled),
                "identified_at_operating_point": sum(
                    1 for r in sbest.values() if r["bitscore"] >= args.operating_bitscore),
                "bitscore_sweep_contigs": hit_at,
                "bitscore_sweep_frac": {k: v / len(shuffled) for k, v in hit_at.items()},
                "max_bitscore": max((r["bitscore"] for r in sbest.values()), default=None),
                "max_pident": max((r["pident"] for r in sbest.values()), default=None),
            }
            consulted.searched(f"protein index, shuffled arm", db, queries=len(shuffled),
                               hits=shuffled_report["by_index"][db.stem][
                                   "identified_at_operating_point"])

    # ---- what it removed, by name. The reason the pile looked the way it did.
    def subject_words(rows) -> list:
        """Swiss-Prot FASTA ids are `sp|ACC|ENTRY_NAME`; the entry name's stem is the
        protein's short name, which is what makes a block of ribosomal genes visible.
        A word census, not a classification: it carries no claim beyond what the subject
        line says, and is reported as the subject index's own words."""
        c = collections.Counter()
        for r in rows:
            parts = r["sseqid"].split("|")
            entry = parts[2] if len(parts) >= 3 else r["sseqid"]
            c[entry.split("_")[0]] += 1
        return c.most_common(40)

    # The one production headline this re-derivation moves arithmetically. Everything
    # else downstream of the pile -- the tier-2 census, the blind-spot, ranking and
    # public-health stages -- is computed inside a production run and is NOT restated
    # here; see results/PROVENANCE.md debt 7 for what is still owed.
    restated: dict = {"state": "not read", "why": "--identification was not given"}
    if args.identification and args.identification.exists():
        committed = json.loads(args.identification.read_text())
        n_all, b_all = committed["contigs"], committed["bases"]
        n_id = round(committed["identified_frac"] * n_all)
        b_id = round(committed["identified_bases_frac"] * b_all)
        restated = {
            "source": str(args.identification),
            "assembly_contigs": n_all, "assembly_bases": b_all,
            "identified_frac_committed": committed["identified_frac"],
            "identified_frac_with_both_indexes": (n_id + len(newly)) / n_all,
            "identified_bases_frac_committed": committed["identified_bases_frac"],
            "identified_bases_frac_with_both_indexes": (
                b_id + sum(lens[n] for n in newly)) / b_all,
            "unidentified_frac_committed": 1 - committed["identified_frac"],
            "unidentified_frac_with_both_indexes": 1 - (n_id + len(newly)) / n_all,
            "what_this_is_not": ("the read-level cascade's removal fraction, which is a "
                                 "different instrument over reads and cannot be derived "
                                 "from contigs"),
        }

    result = {
        "question": ("how much of the unidentified pile is identifiable by the protein "
                     "indexes the production run declared and did not consult"),
        "operating_point": {
            "diamond_bitscore": args.operating_bitscore,
            "diamond_args": ["--sensitive", "--max-target-seqs 1", "--evalue 10"],
            "protein_dbs": [d.stem for d in args.dmnd],
            "nucleotide_routes": ("NOT re-run. Identification is a union over routes, so "
                                  "adding a protein index can only move contigs out of "
                                  "the pile; the committed pile already carries the "
                                  "nucleotide routes' verdicts"),
        },
        "pile_before": {**describe(pile_names, lens, cov),
                        "source": str(args.pile),
                        "defined_against": ["viral"]},
        "newly_identified": {
            **describe(list(newly), lens, cov),
            "frac_of_pile_contigs": len(newly) / len(pile),
            "frac_of_pile_bases": sum(lens[n] for n in newly) / sum(lens.values()),
            "pident_median": st.median([r["pident"] for r in newly.values()]) if newly
            else None,
            "pident_p10_p90": (
                [sorted(r["pident"] for r in newly.values())[int(0.1 * (len(newly) - 1))],
                 sorted(r["pident"] for r in newly.values())[int(0.9 * (len(newly) - 1))]]
                if newly else None),
            "query_coverage_median": st.median(
                [search_hits.query_coverage(r) for r in newly.values()]) if newly else None,
            "subject_name_census": subject_words(newly.values()),
            "a_pident_here_is": ("identity to the nearest Swiss-Prot protein over the "
                                 "aligned part, measured against this index only, so it "
                                 "is an upper bound on distance"),
        },
        "pile_after": {**describe(remaining, lens, cov),
                       "defined_against": [d.stem for d in args.dmnd] + ["viral"]},
        "per_index": per_index,
        "shuffled_arm": shuffled_report,
        "identified_frac_restated": restated,
        "length_floor_1000nt": {
            "why": ("results/family_sort/ scores the pile's contigs of at least 1,000 nt, "
                    "so the before/after that matters to that result is this one"),
            "before": sum(1 for n in pile_names if lens[n] >= 1000),
            "after": sum(1 for n in remaining if lens[n] >= 1000),
        },
        "consulted": consulted.as_list(),
        "timings_seconds": timings,
    }
    out = args.out / f"redefine_pile_{args.tag}.json"
    out.write_text(json.dumps(result, indent=2))

    # The new pile's names, so the family pass can be re-run on exactly this set.
    (args.out / f"pile_after_{args.tag}.txt").write_text("\n".join(remaining) + "\n")
    with open(args.out / f"newly_identified_{args.tag}.tsv", "w") as h:
        cols = ["contig", "contig_nt", "index", "subject", "pident", "aln_aa", "evalue",
                "bitscore", "query_coverage"]
        h.write("\t".join(cols) + "\n")
        for q, r in sorted(newly.items(), key=lambda kv: -kv[1]["bitscore"]):
            h.write("\t".join(str(x) for x in [
                q, lens[q], r["index"], r["sseqid"], r["pident"], r["length"],
                r["evalue"], r["bitscore"],
                round(search_hits.query_coverage(r), 4)]) + "\n")

    manifest = {
        "script": "experiments/redefine_pile.py",
        **provenance.provenance(__file__),
        "parameters": {k: (str(v) if isinstance(v, Path) else
                           [str(x) for x in v] if isinstance(v, list) else v)
                       for k, v in vars(args).items()},
        "wall_seconds": time.perf_counter() - t_start,
        "timings_seconds": timings,
    }
    (args.out / f"manifest_{args.tag}.json").write_text(json.dumps(manifest, indent=2))
    print(f"pile {len(pile)} -> {len(remaining)}; "
          f"{len(newly)} identified at {args.operating_bitscore:g} bits "
          f"({len(newly) / len(pile):.2%} of contigs)")


if __name__ == "__main__":
    main()
