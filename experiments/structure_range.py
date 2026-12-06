"""Does a structural profile reach below the floor of a translated pairwise search?

THE QUESTION, AND WHY IT IS THE ONE SPEC 12.12 NAMES. `results/distant_range/` populated
20-35% amino-acid identity with 160 real unmutated published genomes by removing relatives
from the index, and found a hard floor under it: strip every relative above 15% identity
and 160 of 160 genomes have no findable relative at all, because below about 20% identity a
translated pairwise search has no significant HSP left for a removal either to take out or
to find. `results/structure_sort/` meanwhile places 65 of the 322 genes nothing else in the
cascade reaches, using a calibrated 3Di profile, and has never been run against a
removal-defined band. This experiment runs it there.

THE INSTRUMENT IS distant_range's, MOVED ONTO THE INDEX THIS ROUTE ACTUALLY OPENS. The
structural route's reference is not hapax's RefSeq viral protein index; it is the SCOPe
ASTRAL-40 superfamily atlas. Running this stage "at the id15 tier" of that experiment
would thin an index this route never consults and leave the query's own near-identical
relatives sitting in the atlas -- the same class of mistake as the two route bugs
distant_range caught, one layer out. So the atlas is what gets thinned, per genome:

  * `id50` / `id35` / `id25` -- remove every superfamily holding a member that a
    translated search aligns to this genome at >= that identity, at E <= 1e-3.
  * `found_e3` -- remove every superfamily holding ANY member the search reaches at
    E <= 1e-3, whatever its identity. THIS IS THE SUB-20% TIER, and it is defined by a
    removal rather than by a measured identity because below the pairwise floor there is
    no HSP to measure an identity from. A placement that survives it is a placement no
    sequence search of this atlas could have made.
  * `found_e10` -- the same removal over every hit DIAMOND reports at all. Strictly more
    aggressive, so it can only make the test harder; it is run because the gate is a
    parameter and a result that depends on it is a result about the gate.

THE REMOVAL IS A UNION OVER ROUTES. blastp of the ORFs this stage queries with, blastp of
the genomes' annotated CDS translations, and blastx of the nucleotide genome, all
`--very-sensitive --max-target-seqs 0`. distant_range found 2,738 subjects only one of its
two routes could see, and at the tier where its axis said every relative was gone, hapax
still called 45% of the panel. One route's removal is not a removal.

THREE ARMS, AND THE BASELINE IS AN ARM
--------------------------------------
  * `tdi` -- the calibrated 3Di profile, `structure_sort`'s own path.
  * `aa` -- an amino-acid profile over the SAME surviving superfamilies, same engine,
    filters off. A profile reaches below where pairwise stops on its own: cognate measured
    2.00x pairwise at 0-10% identity. So a 3Di gain over PAIRWISE is not a gain over a
    profile, and reporting the 3Di arm against the pairwise arm alone would credit the
    alphabet with what the model does.
  * `pairwise` -- the DIAMOND search above. It DEFINES the tiers, so at `found_e3` it
    reads zero by construction, and that zero is reported as a definition and never as a
    measured sensitivity.
  * `tdi_permuted` -- the control: the same domains in groups that are not superfamilies.
    It says whether "placed in a superfamily" needs the grouping to be real. It is not a
    chance null and is not reported as one.

Foldseek's own aligner beats all of these in every band cognate measured and needs
coordinates, which a translated ORF does not have. Its absence is why the token route
exists.

EVERY OPERATING POINT IS CARRIED TWICE. The threshold cognate fitted for each arm at a
matched 1e-3 false-positive rate, and a threshold fitted the same way on THIS run's own
null pool. An imported operating point is an assumption about a population and one has
already failed here: at cognate's amino-acid threshold, 28.1% of shuffled hapax ORFs
placed, so that arm's 180 placements were not placements.

    python experiments/structure_range.py --stage removal ...
    python experiments/structure_range.py --stage score --arm tdi ...
    python experiments/structure_range.py --stage report ...
"""
from __future__ import annotations

import argparse
import collections
import csv
import gzip
import json
import math
import os
import random
import subprocess
import sys
import time
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))

import numpy as np  # noqa: E402

import profile_arms as PA  # noqa: E402
import provenance  # noqa: E402
import structure_sort as SS  # noqa: E402
import token_profile as TP  # noqa: E402

#: The arms' imported thresholds, cognate `runs/deep_families/report_sprof_nofilt/
#: operating_points.csv` at fpr=1e-3, filters off -- the same row `structure_sort` ships
#: with for the 3Di arm. The amino-acid value is carried because the comparison needs it,
#: not because it transports: it is the threshold that let 28.1% of shuffled hapax ORFs
#: place ([[hapax-structure-sort-stage]]), and that is the point of reporting both.
IMPORTED = {
    "tdi": 94.85364532470705,
    "tdi_permuted": 94.85364532470705,
    "aa": 7.596471786499023,
}
IMPORTED_FROM = ("ramics/cognate runs/deep_families/report_sprof_nofilt/"
                 "operating_points.csv, fpr=1e-3, filters off, commit 630d8519b8")

#: The false-positive rate every matched threshold is fitted at, declared before the run.
MATCHED_FPR = 1e-3

#: The tiers. `none` is the full atlas; the rest are removals, defined in the declaration.
TIERS = ("none", "id50", "id35", "id25", "found_e3", "found_e10")

#: The E-value gate the identity tiers and `found_e3` use. A pident over a 20-residue HSP
#: is not a relative, so an identity tier that ignored significance would remove
#: superfamilies for noise and make the band label meaningless.
GATE_E3 = 1e-3


def read_sccs_all(astral: Path) -> dict[str, str]:
    """Every ASTRAL-40 domain's concise classification, from the FASTA's own headers."""
    return SS.read_sccs(astral)


def superfamily_of(code: str) -> str | None:
    fields = code.split(".")
    return ".".join(fields[:3]) if len(fields) >= 3 else None


def diamond_search(diamond: Path, db: Path, query: Path, out: Path, *, kind: str,
                   threads: int) -> dict:
    """One `--very-sensitive --max-target-seqs 0` search, recorded.

    `--max-target-seqs 0` is not an optimisation here, it is what makes a removal a
    removal: a tier applied as a hit filter is only equivalent to a rebuilt index if the
    search reported every hit (`experiments/distant_range.json` amendment 4).
    """
    started = time.time()
    cmd = [str(diamond), kind, "--db", str(db), "--query", str(query), "--out", str(out),
           "--threads", str(threads), "--very-sensitive", "--max-target-seqs", "0",
           "--evalue", "10", "--quiet", "--outfmt", "6", "qseqid", "sseqid", "pident",
           "length", "evalue", "bitscore"]
    done = subprocess.run(cmd, capture_output=True, text=True, check=False)
    if done.returncode != 0:
        raise SystemExit(f"{kind} failed ({done.returncode}): {done.stderr[-1200:]}")
    rows = sum(1 for _ in out.open())
    return {"kind": kind, "query": provenance.rel(query), "rows": rows,
            "seconds": round(time.time() - started, 1),
            "command": " ".join(cmd[:1] + ["<diamond>"] + cmd[2:])}


def genome_of(query_id: str) -> str:
    """The accession a query id belongs to: `NC_001447.1__orf3` -> `NC_001447.1`.

    The CDS route's ids are RefSeq's own (`lcl|NC_001447.1_prot_...`), so both spellings
    are reduced here rather than in three call sites.
    """
    name = query_id
    if name.startswith("lcl|"):
        name = name[4:]
    if "__orf" in name:
        return name.rsplit("__orf", 1)[0]
    if "_prot_" in name:
        return name.split("_prot_")[0]
    return name


def removal_sets(hit_files: list[Path], sccs: dict[str, str], genomes: list[str]
                 ) -> tuple[dict[str, dict[str, set[str]]], dict]:
    """Per tier, per genome, the superfamilies the removal takes out.

    A superfamily is removed when ANY ASTRAL-40 domain classified into it is hit, not only
    one of the capped members a profile is built from: the profile is a model of the
    superfamily, and leaving it in because the hit landed on an uncapped member would be a
    leak with a sampling rule in front of it.
    """
    best: dict[tuple[str, str], tuple[float, float]] = {}
    unmapped: set[str] = set()
    for path in hit_files:
        with path.open() as handle:
            for line in handle:
                q, s, pident, length, evalue, _bits = line.rstrip("\n").split("\t")[:6]
                sf = superfamily_of(sccs.get(s, ""))
                if not sf:
                    unmapped.add(s)
                    continue
                key = (genome_of(q), sf)
                pid, ev = float(pident), float(evalue)
                prev = best.get(key)
                if prev is None or pid > prev[0]:
                    best[key] = (pid, min(ev, prev[1]) if prev else ev)
                elif ev < prev[1]:
                    best[key] = (prev[0], ev)
    removed: dict[str, dict[str, set[str]]] = {t: collections.defaultdict(set)
                                               for t in TIERS}
    for (genome, sf), (pid, ev) in best.items():
        if ev <= 10:
            removed["found_e10"][genome].add(sf)
        if ev <= GATE_E3:
            removed["found_e3"][genome].add(sf)
            for tier, cut in (("id50", 50.0), ("id35", 35.0), ("id25", 25.0)):
                if pid >= cut:
                    removed[tier][genome].add(sf)
    census = {
        "genome_superfamily_pairs_with_a_hit": len(best),
        "subjects_with_no_superfamily": len(unmapped),
        "removed_per_tier_median_over_genomes": {},
        "genomes_with_nothing_removed": {},
        "best_identity_per_genome_over_the_atlas": {},
    }
    for tier in TIERS:
        counts = [len(removed[tier].get(g, ())) for g in genomes]
        census["removed_per_tier_median_over_genomes"][tier] = (
            int(np.median(counts)) if counts else 0)
        census["genomes_with_nothing_removed"][tier] = sum(1 for c in counts if c == 0)
    for genome in genomes:
        ids = [pid for (g, _), (pid, ev) in best.items()
               if g == genome and ev <= GATE_E3]
        census["best_identity_per_genome_over_the_atlas"][genome] = (
            round(max(ids), 2) if ids else None)
    return {t: dict(v) for t, v in removed.items()}, census


def pairwise_calls(hit_files: list[Path], sccs: dict[str, str],
                   removed: dict[str, dict[str, set[str]]], genomes: list[str]) -> dict:
    """The pairwise arm: per tier, which genomes still have a hit in a surviving family.

    At `found_e3` and `found_e10` this is zero by construction, because those tiers are
    defined by removing every superfamily this search reaches. The zero is reported as the
    definition it is.
    """
    hits: dict[str, set[tuple[str, float]]] = collections.defaultdict(set)
    for path in hit_files:
        with path.open() as handle:
            for line in handle:
                q, s, _pid, _ln, evalue, _b = line.rstrip("\n").split("\t")[:6]
                sf = superfamily_of(sccs.get(s, ""))
                if sf:
                    hits[genome_of(q)].add((sf, float(evalue)))
    out = {}
    for tier in TIERS:
        gone = removed.get(tier, {})
        reached = [g for g in genomes
                   if any(sf not in gone.get(g, ()) and ev <= GATE_E3
                          for sf, ev in hits.get(g, ()))]
        out[tier] = {
            "genomes_reached": len(reached),
            "of": len(genomes),
            "by_construction": tier.startswith("found"),
        }
    return out


def build_library(tokens_file: Path, astral: Path, *, min_members: int, cap: int,
                  rng: random.Random, permute: bool) -> tuple[dict, dict, dict, dict]:
    """The superfamily library, its token corpus, its sequences, and its census.

    `permute` reassigns domains to groups of the same sizes at random, keeping the member
    counts and the domains and destroying only the grouping. That is the control arm.

    THE RNG HANDED IN HERE IS A DEDICATED STREAM, AND THAT IS A FIX RATHER THAN A STYLE
    CHOICE. `structure_sort.py` draws the member cap from the same `random.Random(seed)`
    the shuffle arm has already drawn from, so at a FIXED SEED the 40 members of a large
    superfamily depend on how many numbers the null consumed first -- which is to say the
    library is a function of the null's size. Measured while reproducing that stage's
    harness here: 69 of its 70 capped superfamilies get a different draw depending on
    where the stream is, which moves 255 bit scores and swaps 2 of the 65 placements
    while leaving the count at 65. `--library-rng structure_sort` replays that stage's
    consumption order so the difference can be demonstrated rather than asserted.
    """
    corpus = json.loads(tokens_file.read_text())
    library_tokens = corpus["tokens"] if "tokens" in corpus else corpus
    sccs = read_sccs_all(astral)
    library = SS.superfamily_members(library_tokens, sccs, min_members, cap, rng)
    if permute:
        members = sorted(d for fam in library.values() for d in fam)
        rng.shuffle(members)
        permuted, cursor = {}, 0
        for sf, fam in library.items():
            permuted[f"perm::{sf}"] = sorted(members[cursor:cursor + len(fam)])
            cursor += len(fam)
        library = permuted
    seqs = SS.read_fasta(astral)
    return library, library_tokens, seqs, {
        "superfamilies": len(library),
        "domains_in_corpus": len(library_tokens),
        "min_members": min_members, "member_cap": cap, "permuted": permute,
        "members_total": sum(len(v) for v in library.values()),
    }


def score_arm(arm: str, library: dict, library_tokens: dict, seqs: dict,
              queries: dict[str, str], query_tokens: dict[str, str], *,
              threads: int, out: Path) -> dict:
    """Every (query, superfamily) score this arm reports, written as rows.

    THE FULL MATRIX IS KEPT, not the best hit per query. A tier is a subset of
    superfamilies, so a tier's answer is a row filter over this table -- which is what
    makes one scoring pass serve six tiers, and what lets the null's whole score
    distribution fit a matched threshold. Discarding sub-threshold scores inside the loop
    is what `structure_sort` refuses to do for the same reason.
    """
    started = time.time()
    failures: dict[str, str] = {}
    if arm == "aa":
        block, _ = SS._digitise(queries)
    else:
        missing = sorted(set(queries) - set(query_tokens))
        if missing:
            raise SystemExit(
                f"{len(missing)} of {len(queries)} queries have no 3Di token, e.g. "
                f"{missing[:3]}. Run experiments/structure_range_tokens.py first; a "
                f"partial token set would report a rate over the queries that happened "
                f"to be translated.")
        block, _ = SS._digitise({k: query_tokens[k] for k in queries})
        background = TP.token_background(
            {d: library_tokens[d] for fam in library.values() for d in fam})
        joint, mass = TP.target_frequencies(background)
    written = 0
    with gzip.open(out, "wt") as handle:
        handle.write("query\tsuperfamily\tbits\n")
        for index, (sf, members) in enumerate(sorted(library.items()), 1):
            try:
                if arm == "aa":
                    profile, bg = PA.build_aa_profile(
                        {d: seqs[d] for d in members if d in seqs}, sf, threads=threads)
                else:
                    profile, _, bg = TP.build_token_profile(
                        {d: library_tokens[d] for d in members}, sf,
                        background=background, joint=joint)
            except Exception as exc:                  # noqa: BLE001 - recorded, not raised
                failures[sf] = f"{type(exc).__name__}: {exc}"
                continue
            for target, (bits, _ev) in TP.search_profile(
                    profile, bg, block, threads=threads, filters=False).items():
                handle.write(f"{target}\t{sf}\t{bits:.4f}\n")
                written += 1
            if index % 100 == 0:
                print(f"[{arm}] {index}/{len(library)} families, {written} rows, "
                      f"{round(time.time() - started)}s", flush=True)
    if failures and len(failures) == len(library):
        raise SystemExit(
            f"all {len(library)} profiles failed to build, so every count downstream "
            f"would be a statement about this code. First: "
            f"{dict(list(failures.items())[:3])}")
    return {
        "arm": arm, "rows": written, "queries": len(queries),
        "superfamilies": len(library), "superfamilies_failed": len(failures),
        "failures": dict(list(failures.items())[:5]),
        "filters": False,
        "filters_why": "HMMER's heuristic cascade is amino-acid calibrated; cognate "
                       "measured it costing the 3Di arms nothing and an amino-acid "
                       "profile 0.095 of its recall, which made it a comparison the "
                       "baseline could not win. Off for both arms, always.",
        "mat3di_reconstruction_mass": round(mass, 5) if arm != "aa" else None,
        "seconds": round(time.time() - started, 1), "threads": threads,
        "table": str(out),
    }


def read_scores(path: Path) -> dict[str, dict[str, float]]:
    out: dict[str, dict[str, float]] = collections.defaultdict(dict)
    with gzip.open(path, "rt") as handle:
        handle.readline()
        for line in handle:
            query, sf, bits = line.rstrip("\n").split("\t")
            out[query][sf] = float(bits)
    return out


def best_per_query(scores: dict[str, dict[str, float]], queries: list[str],
                   gone: set[str]) -> dict[str, tuple[str | None, float]]:
    """Each query's best surviving superfamily, -inf where it reported nothing.

    -inf rather than absent: a query the search never reported on is a query the arm did
    not fire on, and dropping it would divide by the queries that happened to be scored
    (`cognate-assay-partner-denominator`).
    """
    out = {}
    for query in queries:
        row = {sf: b for sf, b in scores.get(query, {}).items() if sf not in gone}
        if row:
            sf = max(row, key=row.get)
            out[query] = (sf, row[sf])
        else:
            out[query] = (None, -math.inf)
    return out


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--stage", required=True,
                    choices=("removal", "removal_set", "score", "report"))
    ap.add_argument("--arm", choices=("tdi", "aa", "tdi_permuted"))
    ap.add_argument("--astral", type=Path, required=True,
                    help="the ASTRAL-40 FASTA: sequences for the amino-acid arm and the "
                         "domain-to-classification map for every arm")
    ap.add_argument("--scop-tokens", type=Path,
                    help="the observed 3Di corpus cognate's scripts/scop_tokens.py writes")
    ap.add_argument("--panel-genomes", type=Path)
    ap.add_argument("--set-name", help="for --stage removal_set: which query set this is")
    ap.add_argument("--set-faa", type=Path,
                    help="for --stage removal_set: that set's protein queries")
    ap.add_argument("--set-contigs", type=Path,
                    help="for --stage removal_set: the nucleotide records they came from")
    ap.add_argument("--panel-cds", type=Path)
    ap.add_argument("--calls", type=Path,
                    default=Path("results/structure_sort/structure_calls_s1.tsv"),
                    help="only for --library-rng structure_sort and the harness arm")
    ap.add_argument("--assembly", type=Path,
                    default=Path("results/prod_SRR34217566/sample_contigs.fa.gz"),
                    help="only for --library-rng structure_sort")
    ap.add_argument("--sets", default="real",
                    help="which query sets this scoring pass covers")
    ap.add_argument("--diamond", type=Path, default=Path("diamond"))
    ap.add_argument("--library-rng", choices=("dedicated", "structure_sort"),
                    default="dedicated",
                    help="which rng stream the member cap is drawn from. `dedicated` is "
                         "a stream of this stage's own, so the library does not depend on "
                         "the null's size. `structure_sort` replays that stage's order -- "
                         "the shuffle arm over its 253 contigs first -- which is what "
                         "reproduces its committed table gene for gene and what "
                         "demonstrates the coupling.")
    ap.add_argument("--tag", default="",
                    help="a suffix for this pass's score table and nothing else. One arm "
                         "can be scored in several passes - the query sets become ready at "
                         "different times, and a pass is hours - and the reader reads every "
                         "part. Each pass keeps its own manifest, so a mixture of code "
                         "versions across parts is visible rather than averaged "
                         "(CLAUDE.md: a mixture is not a five-seed result).")
    ap.add_argument("--max-families", type=int, default=0,
                    help="cut the library for a smoke run, as structure_sort's own flag "
                         "does. 0 is every family; any other value is recorded and makes "
                         "every count a lower bound rather than a result.")
    ap.add_argument("--min-members", type=int, default=2)
    ap.add_argument("--member-cap", type=int, default=40)
    ap.add_argument("--threads", type=int, default=os.cpu_count() or 4)
    ap.add_argument("--seed", type=int, default=1)
    ap.add_argument("--work", type=Path, required=True)
    ap.add_argument("--out", type=Path, required=True)
    args = ap.parse_args(argv)

    started = time.time()
    rng = random.Random(args.seed)
    args.work.mkdir(parents=True, exist_ok=True)
    args.out.parent.mkdir(parents=True, exist_ok=True)
    declaration = provenance._sha(
        Path(__file__).resolve().parent / "structure_range.json")[:16]

    if args.stage == "removal":
        sccs = read_sccs_all(args.astral)
        db = args.work / "astral40"
        subprocess.run([str(args.diamond), "makedb", "--in", str(args.astral),
                        "-d", str(db), "--quiet"], check=True)
        searches = []
        files = []
        for kind, query, tag in (
            ("blastp", args.work / "real.faa", "orfs"),
            ("blastp", args.panel_cds, "cds"),
            ("blastx", args.panel_genomes, "genome"),
        ):
            out = args.work / f"hits_{tag}.tsv"
            searches.append(diamond_search(args.diamond, db, Path(query), out,
                                           kind=kind, threads=args.threads))
            files.append(out)
        genomes = sorted(SS.read_fasta(args.panel_genomes))
        removed, census = removal_sets(files, sccs, genomes)
        pairwise = pairwise_calls(files, sccs, removed, genomes)
        (args.work / "removed.json").write_text(json.dumps(
            {t: {g: sorted(v) for g, v in d.items()} for t, d in removed.items()}))
        summary = {
            "stage": "removal",
            "tiers": TIERS,
            "gate_for_identity_tiers_and_found_e3": GATE_E3,
            "routes": searches,
            "union_over_routes": "the removal is the union of the three searches; "
                                 "distant_range found 2,738 subjects only one of its two "
                                 "routes could see",
            "census": census,
            "pairwise_arm": pairwise,
            "removed": provenance.rel(args.work / "removed.json"),
            "genomes": len(genomes),
            "declaration_sha256": declaration,
            "seed": args.seed,
            **provenance.provenance(__file__),
            "seconds": round(time.time() - started, 1),
        }
        args.out.write_text(json.dumps(summary, indent=1))
        print(json.dumps({k: summary[k] for k in ("census", "pairwise_arm")}, indent=1))
        return 0

    if args.stage == "removal_set":
        # WHY THIS EXISTS, and it is a correction rather than an extra. The panel is scored
        # with its own findable relatives removed from the atlas; the real non-viral
        # background was not, so its genes were placing against an atlas that still held
        # their own close homologues -- and SCOPe is overwhelmingly cellular, so that is a
        # large advantage. A control scored under easier conditions than the test is the
        # defect this repository keeps finding in its own work: the control has to move
        # with the test (CLAUDE.md, and `cognate-3di-run-traps`' subset-control trap). So
        # the background gets the identical treatment, keyed by its own contigs.
        sccs = read_sccs_all(args.astral)
        db = args.work / "astral40"
        if not db.with_suffix(".dmnd").exists():
            subprocess.run([str(args.diamond), "makedb", "--in", str(args.astral),
                            "-d", str(db), "--quiet"], check=True)
        searches, files = [], []
        for kind, query, tag in (
            ("blastp", args.set_faa, f"{args.set_name}_orfs"),
            ("blastx", args.set_contigs, f"{args.set_name}_nt"),
        ):
            out = args.work / f"hits_{tag}.tsv"
            searches.append(diamond_search(args.diamond, db, Path(query), out,
                                           kind=kind, threads=args.threads))
            files.append(out)
        records = sorted(SS.read_fasta(args.set_contigs))
        removed, census = removal_sets(files, sccs, records)
        pairwise = pairwise_calls(files, sccs, removed, records)
        path = args.work / f"removed_{args.set_name}.json"
        path.write_text(json.dumps(
            {t: {g: sorted(v) for g, v in d.items()} for t, d in removed.items()}))
        summary = {
            "stage": "removal_set", "set": args.set_name,
            "records": len(records), "routes": searches, "census": census,
            "pairwise_arm": pairwise, "removed": provenance.rel(path),
            "why": "the background is scored under the same removal as the panel, because "
                   "a control given an easier atlas than the test is not a control",
            "declaration_sha256": declaration, "seed": args.seed,
            **provenance.provenance(__file__),
            "seconds": round(time.time() - started, 1),
        }
        args.out.write_text(json.dumps(summary, indent=1))
        print(json.dumps({"census": census, "pairwise_arm": pairwise}, indent=1))
        return 0

    if args.stage == "score":
        if not args.arm:
            raise SystemExit("--arm is required for --stage score")
        replay = None
        if args.library_rng == "structure_sort":
            # The exact consumption order of `structure_sort.main`: the shuffle arm over
            # the contigs its 322 genes came from, then the member cap off the same rng.
            rows = list(csv.DictReader(args.calls.open(), delimiter="\t"))
            contigs = sorted({r["orf"].rsplit("__orf", 1)[0] for r in rows})
            assembly = SS.read_fasta(args.assembly)
            _, replay = SS.shuffle_arm_counting_refusals(
                {c: assembly[c] for c in contigs}, rng)
        library, library_tokens, seqs, library_census = build_library(
            args.scop_tokens, args.astral, min_members=args.min_members,
            cap=args.member_cap, rng=rng, permute=args.arm == "tdi_permuted")
        if args.max_families:
            library = dict(sorted(library.items())[: args.max_families])
            library_census["superfamilies"] = len(library)
            library_census["max_families"] = args.max_families
            library_census["this_is_a_smoke_run"] = True
        library_census["library_rng"] = args.library_rng
        library_census["rng_replay_census"] = replay
        queries: dict[str, str] = {}
        for name in args.sets.split(","):
            if not name:
                continue
            queries.update(SS.read_fasta(args.work / f"{name}.faa"))
        # The amino-acid arm reads no tokens, and loading the cache for it would make a
        # missing cache look like a missing arm.
        query_tokens = {}
        if args.arm != "aa":
            import hashlib
            token_cache = json.loads((args.work / "tokens.json").read_text())
            for name, seq in queries.items():
                key = hashlib.sha256(seq.encode()).hexdigest()[:24]
                if key in token_cache:
                    query_tokens[name] = token_cache[key]
        table = args.work / f"scores_{args.arm}{args.tag}.tsv.gz"
        census = score_arm(args.arm, library, library_tokens, seqs, queries,
                           query_tokens, threads=args.threads, out=table)
        summary = {
            "stage": "score", "sets": args.sets, "library": library_census,
            "search": census, "tag": args.tag,
            "imported_threshold": IMPORTED[args.arm],
            "imported_threshold_from": IMPORTED_FROM,
            "declaration_sha256": declaration, "seed": args.seed,
            **provenance.provenance(__file__),
            "seconds": round(time.time() - started, 1),
        }
        args.out.write_text(json.dumps(summary, indent=1))
        print(json.dumps(census, indent=1))
        return 0

    raise SystemExit("--stage report is in structure_range_report.py")


if __name__ == "__main__":
    sys.exit(main())
