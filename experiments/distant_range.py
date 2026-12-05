"""The distant-range test: real published genomes at a real 10-35% identity to the reference.

READ `experiments/distant_range.json` FIRST. It is the pre-declaration - the question, the
three arms, the tool settings, six predictions and the kill conditions - written and committed
before any arm of this ran. Its sha256 is in every manifest this script writes, so
"pre-declared" is checkable rather than asserted.

WHAT THIS DOES DIFFERENTLY FROM `dna_arm.py` AND `bench_matched.py`. Those populate a
divergence axis by MUTATING a published genome: uniform substitution, no indels, no
selection, which `results/bench_matched/` measured as reading nothing at all past 50%
substitution. This one never mutates anything. The queries are 160 unmutated published
genomes and the distance is created by REMOVING RELATIVES FROM THE REFERENCE, then measured
per genome as the realised best length-weighted amino-acid identity to whatever survived.
There is no simulation ceiling, so the 10-20% band is reachable with real sequence.

WHY THE TIERS ARE A HIT FILTER AND NOT 160 REBUILT INDEXES. hapax's decision is the best
bitscore over a genome's HSPs. Removing a protein from the index and discarding the rows
whose subject is that protein give the same best-surviving-bitscore, PROVIDED the search
reported every hit rather than a truncated top-N - which is why every search here runs
`--max-target-seqs 0`. Filtering costs one search instead of one per tier, and it is what
makes a per-family holdout affordable at all: 158 families is 158 rebuilt DIAMOND databases
over 722,823 proteins. The equivalence is not assumed: `verify_filter_equals_rebuild`
rebuilds ONE tier's index for real, re-runs the search against it, and asserts the two
agree genome by genome. If that check fails, no tier number is reported - the filter would
be a shortcut that changed the answer, which is the kind of thing this repo has had to
withdraw claims over.

THE ASYMMETRY, WHICH IS THIS DESIGN'S REAL WEAKNESS. geNomad's 227,897 marker profiles,
VirSorter2's classifiers and Jaeger's network weights were all built on public viral
sequence that contains this panel, and nothing done to hapax's index touches them. So in the
asymmetric arm hapax's number is a LOWER bound and every competitor's is an UPPER bound, and
both words appear on every cell. `results/dna_arm/` already found the tier where VirSorter2
beats hapax (89% against 81% on DNA at id30); this script's job is to find where that
happens on a panel wide enough to bin, not to avoid finding it.
"""
from __future__ import annotations

import argparse
import collections
import json
import statistics
import subprocess
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))

import false_call_cut
import provenance
import region_contest
import search_hits
import shuffle_control
from dna_arm import PROD_CONTIGS, PROD_EVIDENCE
from opensource_bench import read_fasta, write_fasta
from opensource_bench_report import PARSERS, SCORED_EVERYTHING, ToolOutputMissing
from opensource_bench_protein_tier import self_removed_fasta
from viral_call_arms import background_arms

DECLARATION = Path(__file__).resolve().parent / "distant_range.json"
PANEL = Path(__file__).resolve().parent / "distant_panel.json"

#: The realised-identity bins, declared in distant_range.json before any n was known. The
#: band the experiment is about is [10,35), split at 20 and 30 because the project's measured
#: operating point (47.8% median, 96.2% of wastewater ORFs with nothing above 20%) straddles
#: it, and a single 10-35 bin would hide a tool that holds to 30 and dies at 15.
BINS = ((0, 10), (10, 20), (20, 30), (30, 35), (35, 50), (50, 101))

#: The identity tiers. Not dna_arm's id90/id70/id50/id30: those were chosen to bracket a
#: substitution ladder's rungs, and this experiment needs the removals that land a REAL
#: genome in 10-35%, which is a deeper set.
TIERS = ("none", "self", "id50", "id35", "id25", "id15")

#: hapax's production operating point for a viral call, `classify_contigs.py`'s.
OPERATING_BITSCORE = 50.0


def declared() -> dict:
    return json.loads(DECLARATION.read_text())


def panel_rows() -> list[dict]:
    rows = json.loads(PANEL.read_text())["panel"]
    if not rows:
        raise SystemExit(f"{PANEL} declares no panel; run distant_range_panel.py first")
    return rows


def genome_of_protein(sseqid: str, protein_family: dict[str, str]) -> str:
    """A subject's family, or "" when the gpff does not place it.

    "" is not a family and is never treated as one: a protein the gpff leaves unplaced stays
    in every family-held-out index, which makes the family holdout remove LESS than it
    claims and so flatters hapax. That direction is recorded rather than corrected, because
    the alternative - dropping unplaced proteins - would remove 5,640 records' worth of
    index for reasons that have nothing to do with the query.
    """
    return protein_family.get(sseqid, "") or protein_family.get(sseqid.split()[0], "")


# --------------------------------------------------------------------------- tiers

def removed_subjects(panel_hits: Path, min_identity: float,
                     program: str = "diamond_blastp") -> set[str]:
    """Index proteins a panel protein reaches at >= `min_identity` - the tier's removal set.

    THE SAME RULE AS `dna_arm.tier_removed`, AND THE ONLY COPY OF IT HERE. That function
    chooses the subjects and writes the FASTA in one pass over one hit table; this experiment
    needs the choice made over TWO tables, because hapax reaches the index by two routes and
    a tier built from one of them leaks the other. So the choice lives here, as a set, and
    both the hit filter and `verify_filter_equals_rebuild`'s real rebuild read it - one rule,
    not two spellings of one. Importing `tier_removed` and adding a second removal beside it
    is what produced the disagreement that check caught the first time it ran.
    """
    doomed: set[str] = set()
    for row in search_hits.read_hits(panel_hits, program=program):
        if row["pident"] >= min_identity:
            doomed.add(row["sseqid"])
    if not doomed:
        raise SystemExit(
            f"no index protein reaches {min_identity}% identity to any panel protein, so "
            f"this tier removes nothing and would read as a control that did")
    return doomed


def self_subjects(panel_hits: Path) -> set[str]:
    """The panel genomes' own proteins, as they appear as SUBJECTS in the index.

    Found by identity rather than by accession: `self_removed_fasta` removes an index protein
    whose accession matches a panel CDS accession OR whose sequence is byte-identical, and a
    100%-identity full-length hit is the same set reached through the hit table. The
    threshold is 100.0 and the coverage test is on the SUBJECT, so a panel protein that is a
    fragment of a longer index protein does not remove the longer one - which is the
    conservative direction and matches `self_removed_fasta`'s byte-identity test.
    """
    doomed: set[str] = set()
    for row in search_hits.read_hits(panel_hits, program="diamond_blastp"):
        if row["pident"] >= 100.0 and row["length"] >= row["slen"]:
            doomed.add(row["sseqid"])
    return doomed


def tier_filters(panel_hits: Path, genome_hits: Path | None = None) -> dict[str, set[str]]:
    """The removal set for every identity tier, composed so each is a superset of the one above.

    Composition matters: an index protein identical to a panel protein is removed by `self`
    and would be removed by every identity tier anyway, so a tier that did not include
    `self` would be a different removal rather than a deeper one, and the curve across tiers
    would not be monotone for a reason that has nothing to do with distance.
    """
    base = self_subjects(panel_hits)
    out = {"none": set(), "self": set(base)}
    for name in TIERS:
        if not name.startswith("id"):
            continue
        doomed = base | removed_subjects(panel_hits, float(name[2:]))
        if genome_hits is not None:
            # THE REMOVAL HAS TO BE ROUTE-COMPLETE, and the first version was not. The tier
            # was defined from a blastp of the panel's ANNOTATED CDS translations while
            # hapax's call comes from a six-frame blastx of the NUCLEOTIDE genome, and the
            # two routes do not see the same index: 2,738 subjects are reached only by the
            # blastx. So a relative the blastp never aligned was never removed and the
            # blastx found it anyway - at the deepest tier, where the axis said 160 of 160
            # genomes had no surviving relative, hapax still called 45% of them. That is
            # leakage, not retention, and it would have been published as the headline.
            # Removing the union of what BOTH routes reach at the threshold is what makes
            # the tier a statement about hapax's own search rather than about one of its
            # two searches.
            doomed |= removed_subjects(genome_hits, float(name[2:]),
                                       program="diamond_blastx")
        out[name] = doomed
    return out


def family_filter(rows: list[dict], protein_family: dict[str, str]) -> dict[str, str]:
    """genome accession -> the family to hold out for it.

    The second, independent distance instrument. An identity tier is FITTED to the query - it
    removes exactly what the query matches - so a band it produces could be an artefact of
    the fitting. A family is chosen off the gbff's own ORGANISM lineage without looking at a
    single alignment, so the identity it leaves behind is a measurement. The two are compared
    rather than averaged: CLAUDE.md says to chase two instruments that disagree about a
    control before reading any result, and this is the closest thing here to a control on the
    axis itself.
    """
    placed = sum(1 for v in protein_family.values() if v)
    if not placed:
        raise SystemExit("the protein-to-family map places nothing; a family holdout built "
                         "from it would remove nothing and read as a holdout that did")
    return {r.get("versioned_accession") or r["accession"]: r["family"] for r in rows}


# --------------------------------------------------------------------------- distance

def realised_identity(panel_hits: Path, removed: set[str], protein_family: dict[str, str],
                      hold_family: str | None,
                      genome_proteins: dict[str, int]) -> dict[str, dict]:
    """Per genome: the realised best length-weighted aa identity to the surviving index.

    THIS IS THE AXIS, and it is a measurement rather than a setting. For each of a genome's
    own proteins, the best surviving hit's identity; then the mean over the genome's proteins
    weighted by alignment length, so a 900-aa polymerase at 22% is not averaged away by a
    40-aa peptide at 80%. Length-weighting is the same convention `results/bench_matched/`
    used to label its rungs, which is what makes the two experiments' axes comparable.

    WHY THIS IS NOT `matched_specificity.realised_identity`, which CLAUDE.md would otherwise
    require be imported. That function answers a different question: it labels a LADDER RUNG
    by the identity a mutated sequence still achieves against the panel's OWN unmutated
    proteins, from a blastx, summing over every HSP of a query. This one measures a genome's
    distance to the REFERENCE THAT SURVIVED a removal, from a blastp, taking the best
    surviving hit per protein first and then weighting. Both are length-weighted means and
    that convention is deliberately the same so the two experiments' axes can be read
    against each other; the aggregation differs because the units differ - there, one query
    sequence per rung; here, one genome made of many proteins, each of which may have lost
    its relative at a different tier. Importing the ladder's function would have required
    passing it rung rows that do not exist in an experiment with no ladder.

    A GENOME WITH NO SURVIVING HIT IS ITS OWN CELL, never a zero and never dropped. A zero
    would read as "measured at 0% identity", which is a different claim from "no relative was
    found at all", and an empty table and a search that never ran look identical (CLAUDE.md).
    """
    per_protein: dict[str, dict[str, dict]] = collections.defaultdict(dict)
    for row in search_hits.read_hits(panel_hits, program="diamond_blastp"):
        s = row["sseqid"]
        if s in removed:
            continue
        if hold_family is not None and genome_of_protein(s, protein_family) == hold_family:
            continue
        q = row["qseqid"]
        genome = parent_accession(q)
        prev = per_protein[genome].get(q)
        if prev is None or row["bitscore"] > prev["bitscore"]:
            per_protein[genome][q] = row

    out: dict[str, dict] = {}
    for genome, n_prot in genome_proteins.items():
        hits = per_protein.get(genome, {})
        if not hits:
            out[genome] = {"identity": None, "proteins_with_a_relative": 0,
                           "proteins": n_prot, "why": "no surviving relative found"}
            continue
        weight = sum(h["length"] for h in hits.values())
        ident = sum(h["pident"] * h["length"] for h in hits.values()) / weight
        out[genome] = {"identity": round(ident, 2),
                       "proteins_with_a_relative": len(hits), "proteins": n_prot,
                       "aligned_aa": weight,
                       "best_single_pident": round(max(h["pident"] for h in hits.values()), 2)}
    return out


def leak_census(panel_hits: Path, removed: set[str], protein_family: dict[str, str],
                hold_family: str | None, genome_proteins: dict[str, int],
                *, identity: float = 95.0, aligned_aa: int = 50) -> dict:
    """Per tier: the share of genomes that still have a near-identical relative in the index.

    WHY A GRADED REMOVAL NEEDS THIS AND A DATE-BASED ONE NEEDS IT MORE. `results/public_bench/`
    built the same census for its index dates and refuses its report when an arm declared
    clean measures leaky. The failure it guards is different from the route leak this script
    already fixed: a tier can be leakier than its NAME. `id35` promises nothing above 35%
    identity, but it removes what a search can SEE at 35% - so a relative DIAMOND aligned at
    30% while being 97% identical over a short conserved stretch is not removed, and the tier
    reads as a 30% tier while holding a near-identical neighbour.

    THE THRESHOLD PAIR IS THE POINT. Identity alone over a 12-residue motif is noise, so the
    census is identity AND aligned length together, at 95% over 50 aa - the operating point
    that directory used, taken unchanged so the two reports' censuses are comparable.
    """
    best: dict[str, dict] = {}
    for row in search_hits.read_hits(panel_hits, program="diamond_blastp"):
        s = row["sseqid"]
        if s in removed:
            continue
        if hold_family is not None and genome_of_protein(s, protein_family) == hold_family:
            continue
        if row["pident"] < identity or row["length"] < aligned_aa:
            continue
        genome = parent_accession(row["qseqid"])
        prev = best.get(genome)
        if prev is None or row["bitscore"] > prev["bitscore"]:
            best[genome] = row
    leaky = sorted(set(best) & set(genome_proteins))
    return {"operating_point": f">={identity}% identity over >={aligned_aa} aligned aa",
            "genomes_with_a_near_identical_relative": len(leaky),
            "of": len(genome_proteins),
            "percent": round(100.0 * len(leaky) / len(genome_proteins), 2)
            if genome_proteins else None,
            "examples": leaky[:10]}


def parent_accession(qseqid: str) -> str:
    """`lcl|NC_009514.1_prot_YP_001272514.1_1` -> `NC_009514.1`.

    Split on `_prot_` rather than on `_`: the accession and the protein id both contain
    underscores, and `opensource_bench_protein_tier` records that splitting on "_" yields
    "YP" and silently matches nothing.
    """
    stem = qseqid.split("|")[-1]
    return stem.split("_prot_")[0]


def bin_of(identity: float | None) -> str:
    if identity is None:
        return "no measurable relative"
    for lo, hi in BINS:
        if lo <= identity < hi:
            return f"[{lo},{hi})"
    return f"[{BINS[-1][0]},{BINS[-1][1]})"


# --------------------------------------------------------------------------- hapax

def hapax_calls(genome_hits: Path, removed: set[str], protein_family: dict[str, str],
                hold_family: str | None, bitscore: float,
                evalue_below: float | None) -> dict[str, float]:
    """Best surviving viral bitscore per genome, at the declared gate.

    `evalue_below` IS NOT OPTIONAL AND HAS NO DEFAULT. SPEC 12.11 records that
    `classify_contigs.py` applies no significance gate while `region_contest.read_hsps` uses
    E=1e-5, and that the mismatch is open. Every call here states which gate it used and the
    manifest records it, so this experiment measures the mismatch instead of inheriting it:
    pass None for the production classifier's behaviour and
    `search_hits.SIGNIFICANCE_EVALUE` for the contest's.
    """
    best: dict[str, float] = {}
    for row in search_hits.read_hits(genome_hits, program="diamond_blastx"):
        if row["sseqid"] in removed:
            continue
        if hold_family is not None and \
                genome_of_protein(row["sseqid"], protein_family) == hold_family:
            continue
        if evalue_below is not None and not search_hits.passes_floor(
                row, evalue_below=evalue_below):
            continue
        if row["bitscore"] < bitscore:
            continue
        q = row["qseqid"]
        if row["bitscore"] > best.get(q, 0.0):
            best[q] = row["bitscore"]
    return best


def verify_filter_equals_rebuild(work: Path, index_faa: Path, panel_cds_aa: Path,
                                 panel_hits: Path, full_genome_hits: Path,
                                 genomes_fa: Path, tier: str, diamond: str, threads: int,
                                 evalue_below: float | None) -> dict:
    """Rebuild ONE tier's index for real and assert the filter gives the same calls.

    WHY THIS IS A SEPARATE, EXPENSIVE STEP AND NOT A COMMENT. The whole tier arm rests on the
    claim that discarding a search's rows is equivalent to removing those subjects from the
    index and searching again. It is equivalent only because every search here passes
    `--max-target-seqs 0`; with a truncated top-N it is false, silently, and in the direction
    that flatters hapax - the surviving hit a truncated search never reported reads as "no
    relative" to the filter and as a call to the rebuild. So one tier is done both ways and
    the two sets of calls are compared genome by genome. This is the check CLAUDE.md asks
    for: when two instruments disagree about a control, chase that before any result.
    """
    work.mkdir(parents=True, exist_ok=True)
    self_faa = work / "index_self.faa"
    self_stats = self_removed_fasta(index_faa, panel_cds_aa, self_faa)
    # THE REBUILD USES THE SAME REMOVAL SET AS THE FILTER, which is the whole point, and the
    # first version did not: it built the index with `dna_arm.tier_removed`, whose rule reads
    # ONE hit table, so the rebuilt index still held every relative that only the six-frame
    # route reaches. The check then disagreed - 9 genomes called by the rebuild and not by the
    # filter - and the disagreement was not about filtering versus rebuilding at all, it was
    # the route-mismatch bug a second time, in the verification path. The control caught it,
    # which is what it is for.
    #
    # `dna_arm.tier_removed` is therefore NOT imported here. It couples choosing the subjects
    # to writing the FASTA, over one table; this experiment needs the choice made over two.
    # `removed_subjects` is that choice in one place and both the filter and this rebuild
    # read it, so there is one rule and not two spellings of one.
    filters = tier_filters(panel_hits, full_genome_hits)
    doomed = filters[tier]
    tier_faa = work / f"index_{tier}.faa"
    kept = dropped = 0
    with self_faa.open() as fh, tier_faa.open("w") as o:
        write = False
        for line in fh:
            if line.startswith(">"):
                write = line[1:].split()[0] not in doomed
                kept += write
                dropped += not write
            if write:
                o.write(line)
    if dropped == 0:
        raise SystemExit(f"the {tier} removal took nothing out of the self-removed index, "
                         f"so this rebuild is not a held-out index")
    tier_stats = {"removal_set": len(doomed), "kept": kept, "dropped": dropped,
                  "removal_is": "the union of what the blastp and the blastx routes reach"}
    db = work / f"index_{tier}"
    subprocess.run([diamond, "makedb", "--in", str(tier_faa), "-d", str(db), "--quiet"],
                   check=True)
    hits = work / f"genomes_vs_{tier}.tsv"
    subprocess.run([diamond, "blastx", "-q", str(genomes_fa), "-d", str(db), "-o", str(hits),
                    "--sensitive", "--max-target-seqs", "0", "-p", str(threads), "--quiet",
                    *search_hits.outfmt_args(diamond=True)], check=True)
    rebuilt = hapax_calls(hits, set(), {}, None, OPERATING_BITSCORE, evalue_below)
    # The filtered side must read the FULL-index search, which is the whole point: the claim
    # under test is that discarding rows from the full search equals searching a smaller
    # index. An earlier version of this function fell back to the rebuilt search's own table
    # when a file was missing, which compares a thing with itself and passes always - a
    # control that cannot fail, which is the defect this check exists to catch elsewhere.
    filtered = hapax_calls(full_genome_hits, doomed, {}, None, OPERATING_BITSCORE,
                           evalue_below)
    only_rebuilt = sorted(set(rebuilt) - set(filtered))
    only_filtered = sorted(set(filtered) - set(rebuilt))
    return {"tier": tier, "self_removal": self_stats, "tier_removal": tier_stats,
            "calls_rebuilt": len(rebuilt), "calls_filtered": len(filtered),
            "only_in_rebuilt": only_rebuilt[:20], "only_in_filtered": only_filtered[:20],
            "agree": not only_rebuilt and not only_filtered}


# --------------------------------------------------------------------------- nulls

def write_null_arm(genomes_fa: Path, out: Path, seed: int) -> dict:
    """The panel genomes through the SHARED dinucleotide shuffle, never a local copy.

    NAMED `write_null_arm` AND NOT `write_shuffled` DELIBERATELY. tests/test_shuffle_control.py
    carries a tripwire that fails on any top-level function in experiments/ whose name
    contains "shuffle" and which is not a declared importer, and it fired on this one. The
    right response is the rename, not an entry on the allow-list: this function does not
    shuffle anything - it calls the shared module and writes the arm - so a name that reads
    as a shuffle implementation is the wrong name for it, and widening the tripwire to
    accommodate a misnomer is how the next real copy gets through.

    `experiments/shuffle_control.py`, imported. Two scripts once each carried their own naive
    shuffle that returned the input unchanged on a dead-ended walk; it fired for 2.85% of
    contigs and every "shuffled" contig with a significant protein hit was one of them, which
    published an existence ratio and two kills of other people's fields, all withdrawn. The
    shared module raises where the copies fell back.
    """
    import random
    seqs: dict[str, str] = {}
    name, buf = None, []
    for line in genomes_fa.read_text().splitlines():
        if line.startswith(">"):
            if name:
                seqs[name] = "".join(buf)
            name, buf = line[1:].split()[0], []
        else:
            buf.append(line.strip())
    if name:
        seqs[name] = "".join(buf)
    # `shuffle_arm` returns {"shuffled": {...}, "census": {...}}, NOT the sequences. The
    # first version of this function iterated the whole return value and wrote a two-record
    # null that every tool would have read as clean - a null that cannot fire, which is the
    # defect [[cognate-control-must-be-able-to-fail]] names and which this repo has already
    # published once. The census is carried into the manifest because a drop rate is not a
    # perturbation to ignore: 2.85% of contigs falling through a broken walk once supplied
    # 304 of 304 of a null's significant hits.
    arm = shuffle_control.shuffle_arm(seqs, random.Random(seed), kind="dinuc")
    written = arm["shuffled"]
    if len(written) < 0.9 * len(seqs):
        raise SystemExit(
            f"the dinucleotide shuffle returned {len(written)} of {len(seqs)} sequences; "
            f"a null missing a tenth of its arm reads as a clean null for the wrong reason")
    with out.open("w") as fh:
        for k, v in written.items():
            fh.write(f">{k}_shuf_s{seed}\n{v}\n")
    return {"sequences_offered": len(seqs), "sequences_written": len(written),
            "census": arm["census"], "seed": seed,
            "module": "experiments/shuffle_control.py"}


# --------------------------------------------------------------------------- main

def cmd_distance(args: argparse.Namespace) -> None:
    rows = panel_rows()
    protein_family = json.loads(args.protein_family.read_text()) if args.protein_family \
        else {}
    genome_proteins = {(r.get("versioned_accession") or r["accession"]): r["n_proteins"]
                       for r in rows}
    families = family_filter(rows, protein_family) if protein_family else {}
    filters = tier_filters(args.panel_hits, args.genome_hits)

    axis: dict[str, dict] = {}
    for tier in TIERS:
        axis[tier] = realised_identity(args.panel_hits, filters[tier], protein_family, None,
                                       genome_proteins)
    if families:
        per_genome: dict[str, dict] = {}
        for genome, family in families.items():
            one = realised_identity(args.panel_hits, filters["self"], protein_family, family,
                                    {genome: genome_proteins[genome]})
            per_genome[genome] = one[genome]
        axis["family_holdout"] = per_genome

    leaks = {}
    for tier in TIERS:
        leaks[tier] = leak_census(args.panel_hits, filters[tier], protein_family, None,
                                  genome_proteins)
    if families:
        per_genome_leak = 0
        for genome, family in families.items():
            one = leak_census(args.panel_hits, filters["self"], protein_family, family,
                              {genome: genome_proteins[genome]})
            per_genome_leak += one["genomes_with_a_near_identical_relative"]
        leaks["family_holdout"] = {
            "operating_point": ">=95% identity over >=50 aligned aa",
            "genomes_with_a_near_identical_relative": per_genome_leak,
            "of": len(families),
            "percent": round(100.0 * per_genome_leak / len(families), 2),
            "examples": [],
        }
    # A tier whose name promises depth and whose census says otherwise is not a distant-range
    # tier, and the report refuses rather than printing it with a caveat.
    for tier, census in leaks.items():
        nominal = float(tier[2:]) if tier.startswith("id") else None
        if nominal is not None and nominal < 95.0 and census["percent"] > 0.0:
            raise SystemExit(
                f"tier {tier} promises nothing above {nominal}% identity and "
                f"{census['genomes_with_a_near_identical_relative']} of {census['of']} "
                f"genomes still have a relative at {census['operating_point']} "
                f"(e.g. {census['examples'][:3]}). The tier is leakier than its label; no "
                f"number from it is a distant-range number.")

    spread = {}
    for name, per in axis.items():
        vals = [v["identity"] for v in per.values() if v["identity"] is not None]
        spread[name] = {
            "n_with_a_relative": len(vals),
            "n_without": sum(1 for v in per.values() if v["identity"] is None),
            "median": round(statistics.median(vals), 2) if vals else None,
            "min": round(min(vals), 2) if vals else None,
            "max": round(max(vals), 2) if vals else None,
            "iqr": ([round(q, 2) for q in statistics.quantiles(vals, n=4)]
                    if len(vals) >= 4 else None),
            "bins": dict(collections.Counter(bin_of(v["identity"]) for v in per.values())),
        }

    args.out.mkdir(parents=True, exist_ok=True)
    (args.out / "axis.json").write_text(json.dumps(axis, indent=2) + "\n")
    manifest = {
        "script": "experiments/distant_range.py distance",
        **provenance.provenance(__file__),
        "seed": args.seed,
        "declaration_sha256": provenance._sha(DECLARATION),
        "panel_sha256": provenance._sha(PANEL),
        "tiers": {t: len(filters[t]) for t in TIERS},
        "removal_is_a_hit_filter": (
            "Every tier here is applied by discarding the hit rows whose SUBJECT the tier "
            "removes, not by rebuilding the index. Equivalent only because every search ran "
            "--max-target-seqs 0; `verify` rebuilds one tier for real and compares."),
        "spread": spread,
        "leak_census": leaks,
        "why_a_leak_census": (
            "The same check results/public_bench/ runs on its index dates, at the same "
            "operating point so the two are comparable. It guards a different failure from "
            "the route leak: a tier removes what a search can SEE at its threshold, so a "
            "relative aligned at 30% while being near-identical over a short conserved "
            "stretch would survive a 35% tier and make it read deeper than it is."),
    }
    (args.out / "distance_manifest.json").write_text(json.dumps(manifest, indent=2) + "\n")
    print(json.dumps(spread, indent=2))


def cmd_build(args: argparse.Namespace) -> None:
    """The shuffled null and the real non-viral negative. There is no ladder to build.

    THE TWO NEGATIVES ANSWER DIFFERENT QUESTIONS and CLAUDE.md requires both: a shuffled
    null says what a tool reads on sequence carrying no information, and a bias statement
    says what it reads on REAL input for the wrong reason - only the second can be removed by
    a control. A tool that is clean on the shuffle and calls 47% of real wastewater
    background viral has a specificity problem the shuffle cannot see, which is exactly what
    `results/dna_arm/` measured for geNomad `--relaxed`.

    The background arm is `dna_arm`'s, imported: the same `background_taxonomic` set from the
    same committed production evidence table, sampled the same way. A second copy of the
    membership rule is how two scripts come to disagree about what the denominator was.
    """
    args.out.mkdir(parents=True, exist_ok=True)
    man: dict = {"nulls": {}}
    for seed in range(1, args.null_seeds + 1):
        man["nulls"][f"s{seed}"] = write_null_arm(
            args.genomes, args.out / f"shuffled_s{seed}.fna", seed)

    arms, _ = background_arms(PROD_EVIDENCE)
    full = arms["background_taxonomic"]
    import random
    rng = random.Random(args.seed)
    sample = sorted(rng.sample(full, min(args.background_n, len(full))))
    contigs = read_fasta(PROD_CONTIGS)
    missing = [c for c in sample if c not in contigs]
    if missing:
        raise SystemExit(
            f"{len(missing)} sampled background contigs are not in {PROD_CONTIGS.name} "
            f"(first: {missing[:3]}); a background arm that silently loses members reads as "
            f"a lower false-call rate")
    write_fasta(args.out / "background.fa", {c: contigs[c] for c in sample}, sample)
    (args.out / "background_members.txt").write_text("".join(f"{c}\n" for c in sample))
    # The declared >=1,500 nt stratum, as a SECOND arm rather than a filter on the first
    # (amendment 3). VirSorter2's own paper works at that length and the declaration named
    # it; results/dna_arm/ sampled the arm unfiltered. Filtering changes the denominator, so
    # replacing the arm would have made this report unreadable against that one - and
    # [[cognate-gate0-mirror-traps]] records what a filter applied after the fact selects.
    # Drawn from the FULL arm, not from the 2,000-contig sample: 69 of that sample clear
    # 1,500 nt, and an arm of 69 contigs cannot measure a sub-1% false-call rate at all -
    # its finest resolution is 1.4%. A denominator too small for the quantity it is meant to
    # bound is a measurement that cannot fail.
    long_pool = sorted(c for c in full
                       if len(contigs.get(c, "")) >= args.background_min_length)
    long_members = sorted(random.Random(args.seed).sample(
        long_pool, min(args.background_n, len(long_pool))))
    write_fasta(args.out / "background_long.fa",
                {c: contigs[c] for c in long_members}, long_members)
    (args.out / "background_long_members.txt").write_text(
        "".join(f"{c}\n" for c in long_members))
    lengths = sorted(len(contigs[c]) for c in sample)
    man["background_long"] = {
        "min_length_nt": args.background_min_length,
        "members": len(long_members),
        "pool_in_full_arm": len(long_pool),
        "finest_resolution_percent": round(100.0 / max(1, len(long_members)), 3),
        "total_nt": sum(len(contigs[c]) for c in long_members),
        "why": "the declared length regime, kept as its own arm so both denominators exist",
    }
    man["background"] = {
        "arm": "background_taxonomic, sampled - the same arm and the same committed "
               "evidence table results/dna_arm/ used",
        "full_arm": len(full), "sampled": len(sample), "seed": args.seed,
        "median_length_nt": lengths[len(lengths) // 2], "total_nt": sum(lengths),
        "what_it_bounds": ("an UPPER bound on each tool's false-call rate in both "
                           "directions: a contig Kraken2 placed outside Viruses is not "
                           "established as non-viral, and a bacterial contig carrying a "
                           "prophage genuinely contains viral protein"),
    }
    manifest = {
        "script": "experiments/distant_range.py build",
        **provenance.provenance(__file__),
        "seed": args.seed,
        "declaration_sha256": provenance._sha(DECLARATION),
        "panel_sha256": provenance._sha(PANEL),
        "there_is_no_ladder": (
            "This experiment mutates nothing. Distance is created by removing relatives from "
            "the reference and measured per genome, so the competitors run ONCE on real "
            "sequence rather than once per rung."),
        **man,
    }
    (args.out / "build_manifest.json").write_text(json.dumps(manifest, indent=2) + "\n")
    print(json.dumps(man, indent=2))


def retention_by_bin(calls: dict[str, float], axis: dict[str, dict],
                     meta: dict[str, dict], kind: str | None = None,
                     max_length: int | None = None) -> dict[str, dict]:
    """Per realised-identity bin: how many genomes the tool called, over how many were asked.

    BINNED ON REALISED IDENTITY, NEVER ON THE TIER NAME. A tier is a setting; the identity it
    achieved on a given genome is a measurement, and two genomes at the same tier can sit 15
    points apart. Reporting by tier would average those together and call the result a
    distance.

    `max_length` exists because results/dna_arm/ measured that a bare DNA-versus-RNA split
    confounds type with size in the direction that flatters DNA for every tool - geNomad's
    DNA retention falls 74% to 40% once matched at <=10 kb, and hapax's own split REVERSES.
    Only the length-matched column is quotable about nucleic-acid type.
    """
    out: dict[str, dict] = {}
    for genome, cell in axis.items():
        m = meta.get(genome)
        if m is None:
            raise KeyError(f"{genome} is in the axis but not in the panel declaration")
        if kind is not None and m["kind"] != kind:
            continue
        if max_length is not None and m["length"] > max_length:
            continue
        b = bin_of(cell["identity"])
        e = out.setdefault(b, {"asked": 0, "called": 0, "genomes": []})
        e["asked"] += 1
        if genome in calls:
            e["called"] += 1
        else:
            e["genomes"].append(genome)
    for b, e in out.items():
        e["retention_percent"] = round(100.0 * e["called"] / e["asked"], 1) if e["asked"] else None
        # Declared in distant_range.json before any n was known: a bin under 10 genomes is a
        # COUNT, and under 5 it is the list. A percentage over 3 genomes is a number with a
        # resolution of 33 points pretending to be a rate.
        e["report_as"] = ("list" if e["asked"] < 5 else
                          "count" if e["asked"] < 10 else "percent")
        e["missed"] = sorted(e.pop("genomes"))[:20]
    return out


def false_call_rate(calls: dict[str, float], members: list[str],
                    scored: set[str] | None, arm: str) -> dict:
    """Both denominators, always. Asked and scored are different questions.

    results/dna_arm/ shipped a rate over 100% once, because VirSorter2's scored set does not
    contain its own calls. A rate whose numerator can exceed its denominator is withheld here
    rather than printed, and the two denominators are reported side by side so a tool that
    silently declines most of an arm cannot look specific by not answering.
    """
    asked = len(members)
    hit = sum(1 for m in members if m in calls)
    out = {"arm": arm, "asked": asked, "called": hit,
           "rate_over_asked_percent": round(100.0 * hit / asked, 4) if asked else None}
    if scored is not None:
        n_scored = sum(1 for m in members if m in scored)
        if hit > n_scored:
            out["rate_over_scored_percent"] = None
            out["withheld"] = (f"{hit} calls over {n_scored} scored contigs is a rate above "
                               f"100%, so the scored set is wrong and the rate is withheld")
        else:
            out["scored"] = n_scored
            out["rate_over_scored_percent"] = (round(100.0 * hit / n_scored, 4)
                                               if n_scored else None)
    return out


def cmd_hapax(args: argparse.Namespace) -> None:
    """hapax's protein tier across every removal tier, with its nulls and its negatives.

    BOTH SIGNIFICANCE GATES ARE RUN. SPEC 12.11 records that `classify_contigs.py` applies no
    gate while `region_contest.read_hsps` uses E=1e-5, and that the mismatch is open. Running
    one of them and not saying which is how that mismatch gets inherited by a third report,
    so both are run on every tier and each number carries its gate.
    """
    rows = panel_rows()
    meta = {(r.get("versioned_accession") or r["accession"]): r for r in rows}
    protein_family = json.loads(args.protein_family.read_text()) if args.protein_family else {}
    axis_all = json.loads((args.axis / "axis.json").read_text())
    filters = tier_filters(args.panel_hits, args.genome_hits)
    families = family_filter(rows, protein_family) if protein_family else {}

    bg_members = [l.strip() for l in args.background_members.open() if l.strip()]
    bg_long = [l.strip() for l in args.background_long_members.open() if l.strip()]

    gates = {"no_gate_classify_contigs": None,
             "evalue_1e-5_region_contest": search_hits.SIGNIFICANCE_EVALUE}
    result: dict = {}
    for gate_name, gate in gates.items():
        per_tier: dict = {}
        for tier in list(TIERS) + (["family_holdout"] if families else []):
            if tier == "family_holdout":
                calls: dict[str, float] = {}
                for genome, family in families.items():
                    one = hapax_calls(args.genome_hits, filters["self"], protein_family,
                                      family, OPERATING_BITSCORE, gate)
                    if genome in one:
                        calls[genome] = one[genome]
                removed = filters["self"]
            else:
                removed = filters[tier]
                calls = hapax_calls(args.genome_hits, removed, protein_family, None,
                                    OPERATING_BITSCORE, gate)
            axis = axis_all[tier]
            entry = {
                "index_proteins_removed": len(removed),
                "all": retention_by_bin(calls, axis, meta),
                "DNA": retention_by_bin(calls, axis, meta, kind="DNA"),
                "RNA": retention_by_bin(calls, axis, meta, kind="RNA"),
                "DNA_at_most_10kb": retention_by_bin(calls, axis, meta, kind="DNA",
                                                     max_length=10_000),
                "RNA_at_most_10kb": retention_by_bin(calls, axis, meta, kind="RNA",
                                                     max_length=10_000),
                "called_total": len(calls),
            }
            # The nulls and the negatives do not move with the tier the way the panel does -
            # the removal set is defined by the PANEL's proteins - but they are recomputed at
            # every tier anyway, because a removal that happened to delete the index protein
            # a background contig was matching would lower the false-call rate for a reason
            # that has nothing to do with specificity, and reading it once would hide that.
            nulls = []
            for path in args.null_hits:
                nc = hapax_calls(path, removed, protein_family, None, OPERATING_BITSCORE, gate)
                nulls.append({"file": path.name, "called": len(nc), "asked": 160,
                              "rate_percent": round(100.0 * len(nc) / 160, 3)})
            entry["shuffled_null"] = {
                "per_seed": nulls,
                "observed_spread_percent": [min(n["rate_percent"] for n in nulls),
                                            max(n["rate_percent"] for n in nulls)],
                "note": ("five seeds give an honest RANGE and a useless variance; this is an "
                         "observed spread, not an estimate of dispersion (CLAUDE.md)"),
            }
            bgc = hapax_calls(args.background_hits, removed, protein_family, None,
                              OPERATING_BITSCORE, gate)
            bglc = hapax_calls(args.background_long_hits, removed, protein_family, None,
                               OPERATING_BITSCORE, gate)
            entry["background_taxonomic"] = false_call_rate(
                bgc, bg_members, None, "background_taxonomic, 2,000-contig sample")
            entry["background_taxonomic_at_least_1500nt"] = false_call_rate(
                bglc, bg_long, None, "background_taxonomic, >=1,500 nt")
            per_tier[tier] = entry
        result[gate_name] = per_tier

    args.out.mkdir(parents=True, exist_ok=True)
    (args.out / "hapax.json").write_text(json.dumps(result, indent=2) + "\n")
    manifest = {
        "script": "experiments/distant_range.py hapax",
        **provenance.provenance(__file__),
        "seed": args.seed,
        "declaration_sha256": provenance._sha(DECLARATION),
        "panel_sha256": provenance._sha(PANEL),
        "operating_bitscore": OPERATING_BITSCORE,
        "significance_gates_run": {k: v for k, v in gates.items()},
        "why_both_gates": ("SPEC 12.11: classify_contigs.py applies no gate and "
                           "region_contest.read_hsps uses E=1e-5. Running one without saying "
                           "which is how that mismatch is inherited."),
        "what_this_column_is": ("a LOWER bound on hapax. Its index is stripped at every tier "
                                "and no competitor's reference is touched, so every "
                                "competitor's number in this experiment is an UPPER bound "
                                "against it."),
    }
    (args.out / "hapax_manifest.json").write_text(json.dumps(manifest, indent=2) + "\n")
    summary = {g: {t: {"all": {b: (e["retention_percent"], e["asked"])
                               for b, e in v["all"].items()},
                       "null_spread": v["shuffled_null"]["observed_spread_percent"],
                       "bg_percent": v["background_taxonomic"]["rate_over_asked_percent"]}
                   for t, v in per.items()}
               for g, per in result.items()}
    print(json.dumps(summary, indent=2))


def cmd_report(args: argparse.Namespace) -> None:
    """Collect every arm: hapax at every tier, and each competitor once on the real panel.

    THE BAND LABEL IS HAPAX'S DISTANCE, AND THAT IS THIS TABLE'S WEAKNESS, not a caption. A
    competitor's cell in the [20,30) bin means "on the genomes whose distance to HAPAX's
    stripped index is 20-30%", because geNomad's 227,897 marker profiles, VirSorter2's
    classifiers and Jaeger's weights cannot be stripped by anything done here. So hapax's
    column is a LOWER bound and every competitor's is an UPPER bound, and the two words are
    printed on the table rather than left to the reader.
    """
    rows = panel_rows()
    meta = {(r.get("versioned_accession") or r["accession"]): r for r in rows}
    panel_names = set(meta)
    axis_all = json.loads((args.axis / "axis.json").read_text())
    hapax = json.loads((args.hapax / "hapax.json").read_text())
    bg_members = [l.strip() for l in args.background_members.open() if l.strip()]
    bg_long = [l.strip() for l in args.background_long_members.open() if l.strip()]
    null_names = {f"{g}_shuf_s{seed}" for g in panel_names
                  for seed in range(1, args.null_seeds + 1)}

    tools: dict = {}
    for spec in args.run:
        label, tool, path = spec.split(":", 2)
        try:
            parsed = PARSERS[tool](Path(path))
        except (ToolOutputMissing, FileNotFoundError) as exc:
            # A tool whose output is missing is recorded as missing. An absent table and a
            # tool that called nothing look identical, and this repo has published the
            # second when it meant the first.
            tools[label] = {"tool": tool, "ran": False, "why": str(exc)}
            continue
        calls, scored = parsed["calls"], parsed["scored"]
        scored_set = (None if scored is None else
                      (panel_names | null_names | set(bg_members) | set(bg_long)
                       if scored == SCORED_EVERYTHING else set(scored)))
        panel_calls = {n: 1.0 for n in calls if n in panel_names}
        entry: dict = {"tool": tool, "ran": True, "table": parsed.get("table"),
                       "calls_total": len(calls),
                       "scored_total": (None if scored_set is None else len(scored_set)),
                       "what_this_column_is": (
                           "an UPPER bound: this tool's reference was NOT stripped, and the "
                           "band label is the genome's distance to hapax's stripped index"),
                       }
        for name, kw in (("all", {}), ("DNA", {"kind": "DNA"}), ("RNA", {"kind": "RNA"}),
                         ("DNA_at_most_10kb", {"kind": "DNA", "max_length": 10_000}),
                         ("RNA_at_most_10kb", {"kind": "RNA", "max_length": 10_000})):
            entry[name] = retention_by_bin(panel_calls, axis_all[args.band_tier], meta, **kw)
        per_seed = []
        for seed in range(1, args.null_seeds + 1):
            names = [f"{g}_shuf_s{seed}" for g in panel_names]
            present = [n for n in names if scored_set is None or n in scored_set]
            hit = sum(1 for n in names if n in calls)
            per_seed.append({"seed": seed, "asked": len(names), "called": hit,
                             "rate_percent": round(100.0 * hit / len(names), 3),
                             "scored": len(present)})
        # A null arm that was never handed to the tool is not a clean null. VirSorter2 runs
        # one seed by declaration (amendment 2), so the seeds it never saw are dropped from
        # the spread and said to be dropped, rather than counted as zeros.
        seen = [p for p in per_seed if p["scored"] > 0]
        entry["shuffled_null"] = {
            "per_seed": per_seed,
            "seeds_the_tool_actually_saw": [p["seed"] for p in seen],
            "observed_spread_percent": ([min(p["rate_percent"] for p in seen),
                                         max(p["rate_percent"] for p in seen)]
                                        if seen else None),
            "note": ("a null a tool never saw is not a zero; seeds with nothing scored are "
                     "excluded from the spread and listed"),
        }
        entry["background_taxonomic"] = false_call_rate(
            {n: 1.0 for n in calls}, bg_members, scored_set,
            "background_taxonomic, 2,000-contig sample")
        entry["background_taxonomic_at_least_1500nt"] = false_call_rate(
            {n: 1.0 for n in calls}, bg_long, scored_set,
            "background_taxonomic, >=1,500 nt")
        tools[label] = entry

    out = {
        "band_tier_used_for_the_label": args.band_tier,
        "why_one_tier_labels_the_competitors": (
            "A competitor runs ONCE on the unmutated panel - there is no ladder and nothing "
            "of theirs is stripped - so their retention has to be read against one band "
            "assignment. The tier named here is the one whose realised identities sit in the "
            "band the experiment is about. hapax is reported at every tier separately, so "
            "the comparison can be read at the matching distance rather than at one point."),
        "hapax": hapax,
        "competitors": tools,
    }
    args.out.mkdir(parents=True, exist_ok=True)
    (args.out / "report.json").write_text(json.dumps(out, indent=2) + "\n")
    manifest = {
        "script": "experiments/distant_range.py report",
        **provenance.provenance(__file__),
        "seed": args.seed,
        "declaration_sha256": provenance._sha(DECLARATION),
        "panel_sha256": provenance._sha(PANEL),
        "runs": list(args.run),
        "band_tier": args.band_tier,
        "null_seeds": args.null_seeds,
    }
    (args.out / "report_manifest.json").write_text(json.dumps(manifest, indent=2) + "\n")
    brief = {label: ({"ran": False} if not e.get("ran") else
                     {"all": {b: (v["retention_percent"], v["asked"])
                              for b, v in e["all"].items()},
                      "null": e["shuffled_null"]["observed_spread_percent"],
                      "bg_asked_percent": e["background_taxonomic"]["rate_over_asked_percent"],
                      "bg_scored_percent": e["background_taxonomic"].get(
                          "rate_over_scored_percent")})
             for label, e in tools.items()}
    print(json.dumps(brief, indent=2))


def filtered_hsps(path: Path, removed: set[str], protein_family: dict[str, str],
                  hold_family: str | None, *, program: str = "diamond_blastx") -> dict:
    """`region_contest.read_hsps` with a tier's removal applied to the SUBJECTS.

    The parser is imported, never re-typed: it normalises minus-strand coordinates, and
    `region_contest.contest` raises on a reversed span precisely because a caller that built
    HSPs by hand would make every rival overlap and silently delete the call. The only thing
    this adds is dropping the subjects a tier removed.
    """
    hsps = region_contest.read_hsps(path, program=program)
    if not removed and hold_family is None:
        return hsps
    out: dict[str, list[dict]] = {}
    for name, rows in hsps.items():
        keep = [r for r in rows
                if r["subject"] not in removed
                and not (hold_family is not None
                         and genome_of_protein(r["subject"], protein_family) == hold_family)]
        if keep:
            out[name] = keep
    return out


def cmd_cascade(args: argparse.Namespace) -> None:
    """hapax as main SHIPS it: the protein tier, then the region contest, then the witness.

    WHY THE BARE PROTEIN TIER IS NOT hapax's SPECIFICITY COLUMN. On this experiment's real
    non-viral arm the tier alone reads 18.1% - and the cascade on main does not ship the tier
    alone. `results/region_contest/` takes that class of rate from 17.53% to 1.56% by asking
    whether anything explains the same REGION better, and `results/false_call_cut/` takes it
    to 0.454% by asking whether the viral SUBJECT is itself better explained as cellular.
    Reporting 18.1% beside geNomad's ~0.2% would be a comparison against a version of hapax
    that does not exist, in the direction that flatters the competitor - which is the same
    class of error as reporting a competitor at a handicapped setting, and it is on this side
    of the table.

    THE WITNESS IS RECORDED AS APPLIED OR NOT, never assumed. `false_call_cut`'s own note
    says the production driver does not call the blastp of implicated viral subjects, so
    `subject_witness.applied` reads false on every committed production run. Here it is
    applied when the subject search is supplied and the manifest says which.
    """
    rows = panel_rows()
    meta = {(r.get("versioned_accession") or r["accession"]): r for r in rows}
    protein_family = json.loads(args.protein_family.read_text()) if args.protein_family else {}
    axis_all = json.loads((args.axis / "axis.json").read_text())
    filters = tier_filters(args.panel_hits, args.genome_hits)
    overlap, margin = region_contest.production_point()
    b_point = false_call_cut.arm_grid("B_subject_witness")["production_point"]
    b_overlap, b_margin = b_point["overlap"], b_point["margin_bits"]

    cellular = {arm: region_contest.read_hsps(path) for arm, path in
                (spec.split("=", 1) for spec in args.cellular_hits)}
    cellular = {k: v for k, v in cellular.items()}
    subject_cellular = (region_contest.read_hsps(args.subject_cellular_hits,
                                                 program="diamond_blastp")
                        if args.subject_cellular_hits else None)

    members = {"panel": sorted(meta),
               "background_taxonomic": [l.strip() for l in args.background_members.open()
                                        if l.strip()],
               "background_long": [l.strip() for l in args.background_long_members.open()
                                   if l.strip()]}
    for seed in range(1, args.null_seeds + 1):
        members[f"shuffled_s{seed}"] = [f"{g}_shuf_s{seed}" for g in sorted(meta)]

    viral_paths = dict(spec.split("=", 1) for spec in args.viral_hits)

    result: dict = {}
    for tier in list(TIERS) + (["family_holdout"] if protein_family else []):
        removed = filters["self"] if tier == "family_holdout" else filters[tier]
        per_arm: dict = {}
        for arm, names in members.items():
            path = Path(viral_paths[arm])
            # The family holdout is per genome, so it cannot be one filtered table: each
            # genome's own family comes out for that genome alone.
            if tier == "family_holdout" and arm == "panel":
                viral: dict = {}
                for genome in names:
                    one = filtered_hsps(path, removed, protein_family, meta[genome]["family"])
                    if genome in one:
                        viral[genome] = one[genome]
            else:
                viral = filtered_hsps(path, removed, protein_family, None)
            arm_cell = cellular.get(arm, {})
            contested = region_contest.apply_arm(
                names, viral, arm_cell, overlap=overlap, margin=margin,
                operating_bitscore=OPERATING_BITSCORE)
            entry = {"after_region_contest": contested}
            if subject_cellular is not None:
                kept = []
                refused = []
                for name in contested["kept"]:
                    r = region_contest.contest(
                        viral.get(name, []), arm_cell.get(name, []), overlap=overlap,
                        margin=margin, operating_bitscore=OPERATING_BITSCORE)
                    w = (false_call_cut.witness_refuses(r["call"], subject_cellular,
                                                       overlap=b_overlap, margin=b_margin)
                         if r["call"] is not None else None)
                    (refused if w else kept).append(name)
                entry["after_subject_witness"] = {
                    "asked": contested["asked"], "called": len(kept),
                    "refused_by_the_witness": len(refused),
                    "rate_over_asked_percent": round(100.0 * len(kept) / contested["asked"], 4)
                    if contested["asked"] else None,
                    "applied": True,
                }
                entry["calls"] = sorted(kept)
            else:
                entry["after_subject_witness"] = {
                    "applied": False,
                    "why": ("no blastp of the implicated viral subjects against "
                            "sprot_nonviral was supplied, so the witness is NOT applied and "
                            "every rate below is the contest's, not the shipped cascade's"),
                }
                entry["calls"] = sorted(contested["kept"])
            per_arm[arm] = entry
        panel_calls = {n: 1.0 for n in per_arm["panel"]["calls"]}
        axis = axis_all[tier]
        result[tier] = {
            "index_proteins_removed": len(removed),
            "arms": per_arm,
            "all": retention_by_bin(panel_calls, axis, meta),
            "DNA": retention_by_bin(panel_calls, axis, meta, kind="DNA"),
            "RNA": retention_by_bin(panel_calls, axis, meta, kind="RNA"),
            "DNA_at_most_10kb": retention_by_bin(panel_calls, axis, meta, kind="DNA",
                                                 max_length=10_000),
            "RNA_at_most_10kb": retention_by_bin(panel_calls, axis, meta, kind="RNA",
                                                 max_length=10_000),
        }

    args.out.mkdir(parents=True, exist_ok=True)
    (args.out / "cascade.json").write_text(json.dumps(result, indent=2) + "\n")
    manifest = {
        "script": "experiments/distant_range.py cascade",
        **provenance.provenance(__file__),
        "seed": args.seed,
        "declaration_sha256": provenance._sha(DECLARATION),
        "panel_sha256": provenance._sha(PANEL),
        "region_contest_rule_sha256": provenance._sha(region_contest.RULE),
        "false_call_cut_rule_sha256": provenance._sha(false_call_cut.RULE),
        "operating_point": {"contest_overlap": overlap, "contest_margin": margin,
                            "witness_overlap": b_overlap, "witness_margin": b_margin,
                            "operating_bitscore": OPERATING_BITSCORE},
        "subject_witness_applied": subject_cellular is not None,
        "cellular_index": "sprot_nonviral",
        "why_the_control_matters": (
            "The comparator is a NAME test - it removes what Swiss-Prot CALLS viral - so "
            "prophage genes annotated as bacterial stay in it and the rule refuses some "
            "genuine prophage-borne calls. Stated, not separated."),
    }
    (args.out / "cascade_manifest.json").write_text(json.dumps(manifest, indent=2) + "\n")
    brief = {t: {"bands": {b: (e["retention_percent"], e["asked"])
                           for b, e in v["all"].items()},
                 "bg_percent": v["arms"]["background_taxonomic"]["after_subject_witness"].get(
                     "rate_over_asked_percent",
                     v["arms"]["background_taxonomic"]["after_region_contest"]["rate_after"]),
                 "null_s1_calls": len(v["arms"]["shuffled_s1"]["calls"])}
             for t, v in result.items()}
    print(json.dumps(brief, indent=2))


def cmd_verify(args: argparse.Namespace) -> None:
    out = verify_filter_equals_rebuild(
        args.work, args.index_faa, args.panel_cds_aa, args.panel_hits, args.genome_hits,
        args.genomes_fa, args.tier, args.diamond, args.threads,
        search_hits.SIGNIFICANCE_EVALUE if args.gate else None)
    args.out.mkdir(parents=True, exist_ok=True)
    manifest = {
        "script": "experiments/distant_range.py verify",
        **provenance.provenance(__file__),
        "seed": args.seed,
        "declaration_sha256": provenance._sha(DECLARATION),
        "gate": "1e-5" if args.gate else "none",
        **out,
    }
    (args.out / f"verify_{args.tier}.json").write_text(json.dumps(manifest, indent=2) + "\n")
    print(json.dumps({k: v for k, v in out.items() if k != "tier_removal"}, indent=2))
    if not out["agree"]:
        raise SystemExit(
            "the hit filter and the rebuilt index DISAGREE, so no tier number from this run "
            "is a distant-range number: the filter is a shortcut that changed the answer")


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    sub = ap.add_subparsers(dest="cmd", required=True)

    d = sub.add_parser("distance", help="the realised-identity axis, per tier and per genome")
    d.add_argument("--panel-hits", type=Path, required=True,
                   help="DIAMOND blastp of the panel's CDS translations vs the full viral "
                        "index, --very-sensitive --max-target-seqs 0")
    d.add_argument("--genome-hits", type=Path, required=True,
                   help="DIAMOND blastx of the panel GENOMES vs the full viral index. "
                        "Required, not optional: a tier built from the protein route alone "
                        "leaks every relative only the six-frame route can reach")
    d.add_argument("--protein-family", type=Path,
                   help="index protein accession -> family, from the release's gpff")
    d.add_argument("--out", type=Path, required=True)
    d.add_argument("--seed", type=int, default=1)
    d.set_defaults(func=cmd_distance)

    b = sub.add_parser("build", help="the shuffled null and the real non-viral negative")
    b.add_argument("--genomes", type=Path, required=True)
    b.add_argument("--out", type=Path, required=True)
    b.add_argument("--null-seeds", type=int, default=5)
    b.add_argument("--background-n", type=int, default=2000)
    b.add_argument("--background-min-length", type=int, default=1500,
                   help="the declared length regime for the second background arm; it is a "
                        "property of VirSorter2's published regime, so it is stated here "
                        "and lands in the manifest rather than living inside a call")
    b.add_argument("--seed", type=int, default=1)
    b.set_defaults(func=cmd_build)

    h = sub.add_parser("hapax", help="hapax's protein tier at every removal tier")
    h.add_argument("--panel-hits", type=Path, required=True)
    h.add_argument("--genome-hits", type=Path, required=True,
                   help="DIAMOND blastx of the panel genomes vs the FULL viral index")
    h.add_argument("--null-hits", type=Path, nargs="+", required=True)
    h.add_argument("--background-hits", type=Path, required=True)
    h.add_argument("--background-long-hits", type=Path, required=True)
    h.add_argument("--background-members", type=Path, required=True)
    h.add_argument("--background-long-members", type=Path, required=True)
    h.add_argument("--protein-family", type=Path)
    h.add_argument("--axis", type=Path, required=True, help="the distance step's output dir")
    h.add_argument("--out", type=Path, required=True)
    h.add_argument("--seed", type=int, default=1)
    h.set_defaults(func=cmd_hapax)

    r = sub.add_parser("report", help="collect hapax and every competitor")
    r.add_argument("--run", action="append", required=True,
                   help="label:tool:path, e.g. genomad_full:genomad:/wk/tools/genomad_full")
    r.add_argument("--axis", type=Path, required=True)
    r.add_argument("--hapax", type=Path, required=True)
    r.add_argument("--background-members", type=Path, required=True)
    r.add_argument("--background-long-members", type=Path, required=True)
    r.add_argument("--band-tier", default="id35",
                   help="which tier's realised identities label the competitors' bins; "
                        "stated on the command line because it is an operating point of the "
                        "comparison and belongs in the manifest, not in a default nobody reads")
    r.add_argument("--null-seeds", type=int, default=5)
    r.add_argument("--out", type=Path, required=True)
    r.add_argument("--seed", type=int, default=1)
    r.set_defaults(func=cmd_report)

    c = sub.add_parser("cascade", help="the protein tier, the region contest and the witness")
    c.add_argument("--panel-hits", type=Path, required=True)
    c.add_argument("--genome-hits", type=Path, required=True)
    c.add_argument("--viral-hits", action="append", required=True, metavar="ARM=PATH")
    c.add_argument("--cellular-hits", action="append", required=True, metavar="ARM=PATH")
    c.add_argument("--subject-cellular-hits", type=Path,
                   help="blastp of the implicated viral SUBJECTS vs sprot_nonviral. Without "
                        "it the witness is not applied and the manifest says so")
    c.add_argument("--background-members", type=Path, required=True)
    c.add_argument("--background-long-members", type=Path, required=True)
    c.add_argument("--protein-family", type=Path)
    c.add_argument("--axis", type=Path, required=True)
    c.add_argument("--null-seeds", type=int, default=5)
    c.add_argument("--out", type=Path, required=True)
    c.add_argument("--seed", type=int, default=1)
    c.set_defaults(func=cmd_cascade)

    v = sub.add_parser("verify", help="rebuild one tier's index and compare with the filter")
    v.add_argument("--work", type=Path, required=True)
    v.add_argument("--index-faa", type=Path, required=True)
    v.add_argument("--panel-cds-aa", type=Path, required=True)
    v.add_argument("--panel-hits", type=Path, required=True)
    v.add_argument("--genome-hits", type=Path, required=True,
                   help="the FULL-index blastx the filter is applied to")
    v.add_argument("--genomes-fa", type=Path, required=True)
    v.add_argument("--tier", default="id25")
    v.add_argument("--diamond", default="diamond")
    v.add_argument("--threads", type=int, default=2)
    v.add_argument("--gate", action="store_true")
    v.add_argument("--out", type=Path, required=True)
    v.add_argument("--seed", type=int, default=1)
    v.set_defaults(func=cmd_verify)

    args = ap.parse_args()
    args.func(args)


if __name__ == "__main__":
    main()
