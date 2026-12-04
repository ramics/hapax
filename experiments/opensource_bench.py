"""Benchmark the open-source virus-identification pipelines against this cascade.

WHY THIS FILE EXISTS. Every number in `results/` so far compares this repo against itself:
a stage against its own earlier operating point, a profile against pairwise search, a pile
against a known positive. None of it says how the cascade stands against the tools somebody
else would reach for first - geNomad, VirSorter2, Jaeger - on this repo's own assembly. Imo
asked for that comparison on 2026-12-04.

WHAT IS AND IS NOT COMPARABLE. These tools do not answer the same question as the cascade.
geNomad and VirSorter2 answer *is this sequence viral*; the cascade's tier 1 answers *can
anything name this sequence*, and uses a viral protein index to REMOVE what it names rather
than to call it. So the honest comparison is three columns, not one:

  - `labelled`   : the tool put any label on the contig at all (the cascade's "identified",
                   geNomad's chromosome/plasmid/virus assignment, Jaeger's class call).
  - `virus_call` : the tool said *virus* at its own default operating point.
  - `floor`      : how many contigs the tool refused to score at all, because its minimum
                   length excluded them.

THE THIRD COLUMN IS THE ONE THAT DECIDES THIS BENCHMARK and it is why `--min-len` appears
twice below. The committed assembly has a median contig of 448 nt and 1.5% of its contigs
reach 2,000 nt, which is the length at which geNomad is calibrated and the default window
Jaeger scores. A benchmark that reports only calls-over-calls would credit a tool for
declining to answer, so every table here is over the contigs ASKED, and reports the refusal
census beside it. Same rule as `results/known_positive/`: a rate's denominator is the ask.

THE ARMS, all from committed files so this re-runs without a download:

  all               45,180 contigs, `results/prod_SRR34217566/sample_contigs.fa.gz`
  identified        20,738 the cascade named in tier 1 (the known positive)
  pile_committed    24,442 the pile as the production run defined it
  pile_redefined    11,491 the pile after the second protein index was restored
                    (`results/redefine_pile/pile_after_s1.txt`)
  shuffled          all 45,180 through `shuffle_control.dinuc_shuffle` - the false-call
                    floor, same length and same dinucleotide composition
  holdout           the withheld genome of `results/holdout_cascade/`, which this cascade
                    classifies as background and never reports. A tool that flags it beats
                    the cascade on the case the cascade is known to miss.
  panel             published viral genomes down a substitution ladder, for sensitivity
                    against true divergence rather than against database proximity

The subsets are read out of ONE run over `all`, never re-run per arm, so no arm can differ
by operating point - and `pile_redefined` is a subset of `pile_committed`, so a call table
restricted to it is exact in the same sense `results/redefine_pile/` is.

THE PANEL IS A SUBSTITUTION LADDER, NOT EVOLUTION. `spike_holdout.mutate` is imported
rather than re-typed, and it applies uniform substitutions with no indels and no selection,
so a genome at 30% divergence here keeps its gene boundaries. Real divergence does not. The
ladder therefore reads as an upper bound on what these tools retain at a given distance.
Rate 0 is the undiverged control: a tool that misses a published genome at rate 0 is
misconfigured, and the ladder below it cannot be read.
"""
from __future__ import annotations

import argparse
import csv
import gzip
import json
import random
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))

import provenance
from shuffle_control import ShuffleFailed, dinuc_shuffle
from spike_holdout import mutate

ROOT = Path(__file__).resolve().parents[1]
PROD = ROOT / "results/prod_SRR34217566"
CONTIGS = PROD / "sample_contigs.fa.gz"
PILE_COMMITTED = PROD / "run_s1/contigs.jsonl"
PILE_REDEFINED = ROOT / "results/redefine_pile/pile_after_s1.txt"
HOLDOUT = ROOT / "results/holdout_cascade/holdout_contigs.fa"

# The ladder's rungs. 0 is the control; 0.40 is past where any of these tools is expected
# to hold, and is in for the shape of the curve rather than for a number at the end.
RATES = (0.0, 0.05, 0.10, 0.20, 0.30, 0.40)

#: The rungs added after `results/opensource_bench/` reported that its ladder "tops out
#: where the real problem starts": hapax's real contigs sit at a median 47.8% amino-acid
#: identity to anything published and the published ladder stopped at 40% NUCLEOTIDE
#: substitution, which is much nearer. These extend it.
#:
#: WHAT THEY ARE WORTH, STATED BEFORE THEY ARE READ. Uniform random substitution is not
#: evolution: it ignores the genetic code, so it destroys amino-acid identity far faster
#: than real divergence at the same nucleotide distance, and it has no selection, so no
#: site is conserved. Past about 40% the rung ordering stops being a divergence axis and
#: becomes a decay axis. That is why `--panel-identity` exists: every rung is reported at
#: the amino-acid identity it ACHIEVED against the unmutated genomes' own proteins, so the
#: curve can be read against the 47.8% operating point instead of against a substitution
#: rate that means something different in each gene.
RATES_EXTENDED = (0.0, 0.05, 0.10, 0.20, 0.30, 0.40, 0.50, 0.60, 0.70)

# Length bands, chosen as the floors the tools themselves impose: Jaeger scores a whole
# contig below --fsize only down to --min-len (default = fsize = 2000), VirSorter2 defaults
# to 1,500 nt, geNomad is calibrated at 2,000+. 300 is the lower edge of the assembly.
BANDS = ((0, 500), (500, 1000), (1000, 1500), (1500, 2000), (2000, 10**9))


def read_fasta(path: Path) -> dict[str, str]:
    opener = gzip.open if str(path).endswith(".gz") else open
    seqs: dict[str, list[str]] = {}
    name = None
    with opener(path, "rt") as fh:
        for line in fh:
            if line.startswith(">"):
                name = line[1:].strip().split()[0]
                if name in seqs:
                    raise ValueError(f"duplicate sequence name {name} in {path}")
                seqs[name] = []
            elif name is not None:
                seqs[name].append(line.strip())
    return {k: "".join(v) for k, v in seqs.items()}


def write_fasta(path: Path, seqs: dict[str, str], names=None) -> None:
    names = list(seqs) if names is None else list(names)
    with open(path, "w") as fh:
        for n in names:
            fh.write(f">{n}\n{seqs[n]}\n")


def band_of(length: int) -> str:
    for lo, hi in BANDS:
        if lo <= length < hi:
            return f"{lo}-{hi}" if hi < 10**9 else f"{lo}+"
    raise ValueError(length)


def contig_length(name: str, seqs: dict[str, str]) -> int:
    return len(seqs[name])


def build_arms(out: Path, seed: int) -> dict:
    """Write every arm, and return the census that the report's denominators come from."""
    out.mkdir(parents=True, exist_ok=True)
    seqs = read_fasta(CONTIGS)
    pile_committed = [json.loads(l)["contig"] for l in PILE_COMMITTED.open() if l.strip()]
    pile_redefined = [l.strip() for l in PILE_REDEFINED.open() if l.strip()]
    missing = set(pile_committed) - set(seqs)
    if missing:
        raise ValueError(f"{len(missing)} pile contigs are not in the committed assembly")
    if not set(pile_redefined) <= set(pile_committed):
        raise ValueError("the redefined pile is not a subset of the committed pile")
    identified = [k for k in seqs if k not in set(pile_committed)]

    write_fasta(out / "all.fa", seqs)
    # VirSorter2 costs 8m45s per 500 contigs on four threads here, so the whole library is
    # thirteen hours and the shuffled twin another thirteen. Two arms instead, both of them
    # a length regime rather than a budget: `ge1500` is every contig at or above the 1,500
    # nt VirSorter2's own paper works at, and `short1500` is a seeded sample of the same
    # size from BELOW it, so "would it have found anything in the short pile" is answered
    # rather than assumed. The sample is the reason this takes a seed.
    rng_sample = random.Random(f"short1500|{seed}")
    short = sorted(k for k in seqs if len(seqs[k]) < 1500)
    arms = {
        "all": list(seqs),
        "identified": identified,
        "pile_committed": pile_committed,
        "pile_redefined": pile_redefined,
        "newly_identified": sorted(set(pile_committed) - set(pile_redefined)),
        "ge1500": sorted(k for k in seqs if len(seqs[k]) >= 1500),
        "short1500": sorted(rng_sample.sample(short, 1500)),
    }
    for name, members in arms.items():
        (out / f"members_{name}.txt").write_text("".join(f"{m}\n" for m in members))

    # The null. Every sequence or none: a null that silently drops what it cannot shuffle
    # is the defect `shuffle_control` exists for, one level up.
    rng = random.Random(seed)
    shuffled, failed = {}, []
    for name, seq in seqs.items():
        try:
            shuffled[name] = dinuc_shuffle(seq, rng)
        except ShuffleFailed as exc:
            failed.append({"contig": name, "reason": str(exc)})
    if failed:
        raise ShuffleFailed(f"{len(failed)} of {len(seqs)} contigs could not be shuffled")
    write_fasta(out / "shuffled.fa", shuffled)
    # The two VirSorter2 arms get their own FASTAs, real and null, because that tool reads
    # a file rather than a membership list. The null is the SAME contigs shuffled, not a
    # fresh sample, so the two differ in sequence order and nothing else.
    for arm in ("ge1500", "short1500"):
        write_fasta(out / f"{arm}.fa", seqs, arms[arm])
        write_fasta(out / f"{arm}_shuffled.fa", shuffled, arms[arm])

    census = {
        "arms": {k: len(v) for k, v in arms.items()},
        "shuffled": len(shuffled),
        "bands": {},
        "total_nt": sum(len(s) for s in seqs.values()),
    }
    for arm, members in arms.items():
        counts: dict[str, int] = {}
        for m in members:
            counts[band_of(len(seqs[m]))] = counts.get(band_of(len(seqs[m])), 0) + 1
        census["bands"][arm] = counts
    return census


def build_panel(out: Path, panel_fa: Path, seed: int, seeds: int = 5,
                rates=RATES) -> dict:
    """The divergence ladder, plus a shuffled rung of each genome as its own floor."""
    out.mkdir(parents=True, exist_ok=True)
    genomes = read_fasta(panel_fa)
    rows, seqs = [], {}
    for acc, seq in genomes.items():
        for rate in rates:
            # Rate 0 is one sequence, not five: substituting nothing five times gives the
            # same sequence five times and would weight the control rung five-fold.
            for s in ([1] if rate == 0.0 else range(1, seeds + 1)):
                # A string seed is hashed with sha512 by `random.seed`, so it is stable
                # across processes; `hash()` is not, and would make this unreproducible.
                rng = random.Random(f"{acc}|{rate}|{s}|{seed}")
                name = f"{acc}__r{int(rate * 100):02d}__s{s}"
                seqs[name] = mutate(seq, rate, rng)
                rows.append({"name": name, "accession": acc, "rate": rate, "seed": s,
                             "length": len(seq), "arm": "ladder"})
        rng = random.Random(f"shuf|{acc}|{seed}")
        for s in range(1, seeds + 1):
            name = f"{acc}__shuffled__s{s}"
            seqs[name] = dinuc_shuffle(seq, rng)
            rows.append({"name": name, "accession": acc, "rate": None, "seed": s,
                         "length": len(seq), "arm": "shuffled"})
    write_fasta(out / "panel_ladder.fa", seqs)
    with open(out / "panel_rows.tsv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0]), delimiter="\t")
        w.writeheader()
        w.writerows(rows)
    return {"genomes": len(genomes), "sequences": len(seqs), "rates": list(rates),
            "seeds": seeds, "accessions": sorted(genomes)}


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--out", type=Path, required=True, help="work directory for the arms")
    ap.add_argument("--panel", type=Path, default=None,
                    help="FASTA of published viral genomes to build the ladder from")
    ap.add_argument("--seed", type=int, default=1)
    ap.add_argument("--panel-seeds", type=int, default=5)
    ap.add_argument("--rates", default="published",
                    help="`published` is the six rungs results/opensource_bench/ reports "
                         "and is the default so that every committed command reproduces "
                         "unchanged; `extended` adds 50, 60 and 70% substitution, whose "
                         "standing caveat is in RATES_EXTENDED's comment")
    args = ap.parse_args()

    manifest = {"seed": args.seed, "arms": build_arms(args.out, args.seed)}
    if args.panel:
        rates = {"published": RATES, "extended": RATES_EXTENDED}[args.rates]
        manifest["panel"] = build_panel(args.out, args.panel, args.seed,
                                        args.panel_seeds, rates)
        manifest["panel"]["rate_set"] = args.rates
    manifest["provenance"] = provenance.provenance(__file__)
    (args.out / f"arms_manifest_s{args.seed}.json").write_text(
        json.dumps(manifest, indent=2, sort_keys=True) + "\n")
    print(json.dumps(manifest["arms"]["arms"], indent=2))
    if args.panel:
        print(json.dumps({k: v for k, v in manifest["panel"].items()
                          if k != "accessions"}, indent=2))


if __name__ == "__main__":
    main()
