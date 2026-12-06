"""The four query sets of `structure_range`, and their 3Di tokens.

WHY THIS IS A SEPARATE SCRIPT FROM THE EXPERIMENT. CLAUDE.md: a manifest's
`script_sha256` is taken when the manifest is written, not when the run starts, so
editing a script while a run of it is in flight stamps the new hash onto the old code's
output. ProstT5 over these four sets is about six CPU hours on this box at the measured
16.65 ms/residue, and the scoring code it feeds was not written when the translation
started. Splitting the translation into a script that is finished before it is launched
is what lets both carry honest provenance, and the token cache it writes is keyed by each
sequence's own sha256 (`structure_sort.predict_tokens`), so the scoring run re-reads it
for free and a set that gains a query translates only the query.

THE FOUR SETS, and why each one exists.

* `harness` -- the 322 residue genes of `results/structure_sort/`, re-derived from the
  committed 45,180-contig assembly by ORF id rather than from the pile, which this
  repository does not commit. It is the pre-condition declared in
  `experiments/structure_range.json`: that stage must reproduce its own 65 of 322 before
  any number from a new population is believed. cognate's deep-family benchmark does the
  same thing with its amino-acid arms and it is the reason that run's new arm was
  readable at all.

* `real` -- the five longest pyrodigal ORFs >= 60 aa of each of the 160 `distant_range`
  panel genomes. Five rather than all 7,098 because the full set is 9.6 CPU hours for
  this arm alone; the cap makes every genome-level figure a LOWER bound, and it is biased
  in the direction of under-counting reach, because a bit score grows with alignable
  length and the ORFs it drops are the short ones that place least (cognate: 1.2% of
  genes <= 150 aa against 42.7% above 400).

* `null` -- the panel genomes through `shuffle_control.dinuc_shuffle`, imported and never
  reimplemented, then the same gene caller, then the same translator, so both are inside
  the control. Matched to `real` one for one by closest length within the same genome, so
  the length gradient stays readable rather than being confounded by a null whose ORFs
  are systematically shorter. A null drawn from the real ORFs would never test the step
  that decides what a protein is.

* `background` -- every contig of the production run's Kraken2-named non-viral arm at or
  above 1,500 nt, five longest ORFs each. This is the bias statement the shuffled null is
  not: a null says what a field reads on meaningless input, a bias statement says what it
  reads on real input for the wrong reason, and only the second can be removed by a
  control (CLAUDE.md). Its membership is read from the production run's own removal
  evidence through `viral_call_arms.background_arms`, imported, because a membership test
  that includes "no protein hit here" is a control that cannot fail and this repository
  has made that mistake three times.

    python experiments/structure_range_tokens.py --seed 1 \\
        --panel-genomes /home/user/stage/panel_genomes.fna \\
        --prostt5 /home/user/stage/prostt5 \\
        --foldseek /home/user/stage/foldseek/bin/foldseek \\
        --work /home/user/wk/sr --out /home/user/wk/sr/tokens_s1.json
"""
from __future__ import annotations

import argparse
import collections
import csv
import json
import os
import random
import sys
import time
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))

import provenance  # noqa: E402
import shuffle_control  # noqa: E402
import structure_sort as SS  # noqa: E402
import viral_call_arms  # noqa: E402

#: The ORF id every stage of this experiment joins on, `structure_sort`'s own, so a
#: harness row can be matched to the table that named it.
ORF_ID = SS.ORF_ID

#: The query cap, declared in `experiments/structure_range.json` before any arm ran.
TOP_ORFS = 5

#: The minimum ORF length, `structure_sort`'s and `family_sort`'s.
MIN_AA = 60

#: The background stratum, the one `experiments/distant_range.json` declared because it
#: is the length regime VirSorter2's own paper works at.
BACKGROUND_MIN_NT = 1500


def top_orfs(seqs: dict[str, str], *, top: int, min_aa: int) -> dict[str, str]:
    """The `top` longest ORFs >= `min_aa` of each sequence, keyed by `structure_sort`'s id.

    pyrodigal in meta mode, because a contig is not a genome and a single-genome model
    fitted on one record is fitted on the thing being measured. The ORF index in the id is
    the caller's own order, never the length rank, so an id means the same protein here as
    it does in `results/structure_sort/`'s table.
    """
    import pyrodigal
    finder = pyrodigal.GeneFinder(meta=True)
    out: dict[str, str] = {}
    for name in sorted(seqs):
        called = []
        for index, gene in enumerate(finder.find_genes(seqs[name].encode()), 1):
            protein = gene.translate().rstrip("*")
            if len(protein) >= min_aa:
                called.append((ORF_ID.format(contig=name, index=index), protein))
        called.sort(key=lambda kv: (-len(kv[1]), kv[0]))
        for key, protein in called[:top]:
            out[key] = protein
    return out


def harness_set(assembly: Path, calls: Path, min_aa: int) -> tuple[dict[str, str], dict]:
    """`results/structure_sort/`'s 322 genes, recalled from the committed assembly.

    A gene whose recalled length differs from the committed table's is a refusal, not a
    substitution: the whole point of the arm is that it is the same 322 proteins.
    """
    rows = list(csv.DictReader(calls.open(), delimiter="\t"))
    if not rows:
        raise SystemExit(f"{calls} is empty")
    contigs = sorted({r["orf"].rsplit("__orf", 1)[0] for r in rows})
    seqs = SS.read_fasta(assembly)
    missing = [c for c in contigs if c not in seqs]
    if missing:
        raise SystemExit(
            f"{len(missing)} of {len(contigs)} contigs named by {calls} are not in "
            f"{assembly}, e.g. {missing[:3]}"
        )
    called = top_orfs({c: seqs[c] for c in contigs}, top=10**9, min_aa=min_aa)
    out, absent, wrong = {}, [], []
    for row in rows:
        name = row["orf"]
        if name not in called:
            absent.append(name)
            continue
        if int(row["aa_len"]) != len(called[name]):
            wrong.append(f"{name} ({len(called[name])} vs {row['aa_len']})")
        out[name] = called[name]
    if absent or wrong:
        raise SystemExit(
            f"the harness set does not reproduce: {len(absent)} genes absent "
            f"({absent[:3]}), {len(wrong)} at a different length ({wrong[:3]}). "
            "No number from this experiment is readable without it."
        )
    return out, {"genes": len(out), "contigs": len(contigs),
                 "table": provenance.rel(calls), "assembly": provenance.rel(assembly)}


def matched_null(genomes: dict[str, str], real: dict[str, str], rng: random.Random,
                 min_aa: int) -> tuple[dict[str, str], dict]:
    """A shuffled ORF per real query, same genome, closest length.

    Matching within the genome rather than across the panel keeps the base composition of
    the match the composition of the thing matched; matching on length is what makes the
    length gradient in the result readable rather than a comparison of two different
    length distributions. A real query with no shuffled ORF left to match is counted, not
    silently dropped -- an empty cell and a match that was never attempted look identical.
    """
    shuffled, census = SS.shuffle_arm_counting_refusals(genomes, rng)
    pool: dict[str, list[tuple[str, str]]] = collections.defaultdict(list)
    for name, orf in sorted(top_orfs(shuffled, top=10**9, min_aa=min_aa).items()):
        source = name.rsplit("__orf", 1)[0].replace("shuf::", "", 1)
        pool[source].append((name, orf))
    out, unmatched = {}, []
    for name in sorted(real, key=lambda k: (-len(real[k]), k)):
        source = name.rsplit("__orf", 1)[0]
        candidates = pool.get(source) or []
        if not candidates:
            unmatched.append(name)
            continue
        want = len(real[name])
        best = min(candidates, key=lambda kv: (abs(len(kv[1]) - want), kv[0]))
        candidates.remove(best)
        out[best[0]] = best[1]
    census.update({
        "matched": len(out),
        "real_queries_with_no_match": len(unmatched),
        "unmatched_examples": unmatched[:5],
        "matching_rule": "per real query, an unused shuffled ORF from the same genome "
                         "with the closest length; ties by id",
    })
    return out, census


def background_set(assembly: Path, evidence: Path, *, min_nt: int, top: int,
                   min_aa: int) -> tuple[dict[str, str], dict]:
    """The Kraken2-named non-viral contigs at or above `min_nt`, whole stratum.

    `viral_call_arms.background_arms` is imported rather than re-derived: two scripts
    each deriving "the background" from the same committed evidence is how two arms come
    to differ by one contig with nothing saying which.
    """
    arms, _ = viral_call_arms.background_arms(evidence)
    members = arms["background_taxonomic"]
    seqs = SS.read_fasta(assembly)
    stratum = sorted(c for c in members if len(seqs.get(c, "")) >= min_nt)
    if not stratum:
        raise SystemExit(f"no background_taxonomic contig reaches {min_nt} nt")
    proteins = top_orfs({c: seqs[c] for c in stratum}, top=top, min_aa=min_aa)
    return proteins, {
        "arm": "background_taxonomic",
        "members": len(members),
        "stratum_min_nt": min_nt,
        "contigs_in_stratum": len(stratum),
        "orfs": len(proteins),
        "whole_stratum_not_a_sample": True,
        "what_it_cannot_say": "a contig Kraken2 placed outside Viruses is not established "
                              "as non-viral, and a bacterial contig carrying a prophage is "
                              "genuinely both, so the rate it yields is an upper bound in "
                              "both directions (results/viral_calls/).",
        "evidence": provenance.rel(evidence),
    }


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--panel-genomes", type=Path, required=True,
                    help="the 160 distant_range panel genomes, nucleotide")
    ap.add_argument("--assembly", type=Path,
                    default=Path("results/prod_SRR34217566/sample_contigs.fa.gz"))
    ap.add_argument("--evidence", type=Path,
                    default=Path("results/prod_SRR34217566/run_s1/removal_evidence.tsv"))
    ap.add_argument("--calls", type=Path,
                    default=Path("results/structure_sort/structure_calls_s1.tsv"))
    ap.add_argument("--prostt5", type=Path, required=True)
    ap.add_argument("--foldseek", type=Path, required=True)
    ap.add_argument("--top", type=int, default=TOP_ORFS)
    ap.add_argument("--min-aa", type=int, default=MIN_AA)
    ap.add_argument("--sets", default="harness,real,null,background",
                    help="which sets to build, in this order. Each is cached, so a "
                         "narrower run is a resume and not a different experiment.")
    ap.add_argument("--threads", type=int, default=os.cpu_count() or 4)
    ap.add_argument("--seed", type=int, default=1)
    ap.add_argument("--work", type=Path, required=True)
    ap.add_argument("--out", type=Path, required=True)
    args = ap.parse_args(argv)

    started = time.time()
    rng = random.Random(args.seed)
    args.work.mkdir(parents=True, exist_ok=True)
    wanted = [s for s in args.sets.split(",") if s]

    genomes = SS.read_fasta(args.panel_genomes)
    sets: dict[str, dict[str, str]] = {}
    census: dict[str, dict] = {}

    if "harness" in wanted:
        sets["harness"], census["harness"] = harness_set(
            args.assembly, args.calls, args.min_aa)
    if "real" in wanted or "null" in wanted:
        real = top_orfs(genomes, top=args.top, min_aa=args.min_aa)
        if "real" in wanted:
            sets["real"] = real
            census["real"] = {
                "genomes": len(genomes), "queries": len(real),
                "residues": sum(map(len, real.values())),
                "top_orfs_per_genome": args.top, "min_aa": args.min_aa,
                "genomes_with_no_query": sorted(
                    g for g in genomes
                    if not any(k.startswith(g + "__orf") for k in real)),
                "the_cap_is_a_lower_bound": "a genome whose sixth ORF would have placed "
                                            "is counted as unreached",
            }
    if "null" in wanted:
        sets["null"], census["null"] = matched_null(genomes, real, rng, args.min_aa)
    if "background" in wanted:
        sets["background"], census["background"] = background_set(
            args.assembly, args.evidence, min_nt=BACKGROUND_MIN_NT, top=args.top,
            min_aa=args.min_aa)

    for name, proteins in sets.items():
        path = args.work / f"{name}.faa"
        path.write_text("".join(f">{k}\n{proteins[k]}\n" for k in sorted(proteins)))
        census.setdefault(name, {})["fasta"] = str(path)
        census[name].setdefault("queries", len(proteins))
        census[name].setdefault("residues", sum(map(len, proteins.values())))

    prices = {}
    for name in wanted:
        proteins = sets[name]
        print(f"[{name}] {len(proteins)} queries, "
              f"{sum(map(len, proteins.values()))} residues", flush=True)
        _, price = SS.predict_tokens(
            proteins, args.foldseek, args.prostt5, args.work / "prostt5",
            args.threads, cache=args.work / "tokens.json")
        prices[name] = price
        print(f"[{name}] done: {json.dumps(price)}", flush=True)

    summary = {
        "sets": census,
        "prostt5": prices,
        "token_cache": str(args.work / "tokens.json"),
        "declaration_sha256": provenance._sha(
            Path(__file__).resolve().parent / "structure_range.json")[:16],
        "seed": args.seed,
        "threads": args.threads,
        **provenance.provenance(__file__),
        "seconds": round(time.time() - started, 1),
    }
    args.out.write_text(json.dumps(summary, indent=1))
    print(json.dumps({k: v for k, v in summary.items() if k in ("sets", "prostt5")},
                     indent=1)[:2000])
    return 0


if __name__ == "__main__":
    sys.exit(main())
