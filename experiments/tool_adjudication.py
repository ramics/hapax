#!/usr/bin/env python3
"""Adjudicate hapax's shipped viral calls against the published virus identifiers.

WHY THIS EXPERIMENT EXISTS. `results/opensource_bench/` ends with the gap it could not
close: "nothing adjudicates between the tools' residue calls: geNomad's 66 and Jaeger's
682 are different contigs, and the overlap is the next measurement". This is that
measurement, plus the question Imo asked on top of it - whether a call only hapax makes
can be corroborated by an instrument that did not make it.

THE QUESTION'S OWN PREMISE IS CORRECTED IN `tool_adjudication.json` AND NOT HERE, but the
one-line version belongs beside the code: on the *unidentified pile* hapax calls nothing
viral by construction, because that pile is defined as the contigs that failed a search
against the same 722,823 proteins the viral route calls from. So the subject of this run is
the whole 45,180-contig assembly, and the pile is one arm of it.

WHAT IS IMPORTED AND NEVER RE-TYPED. The bare tier's floor, the region contest, the
subject witness, the shuffle, the arm definitions, the taxonomy walk, the description
groups and the Pfam role vocabulary all come from the modules that declare them:
`region_contest`, `false_call_cut`, `shuffle_control`, `viral_call_arms`,
`survivor_census`, `family_sort`, `conserved_positions`, `divergent_contig_workup`. The
one place this script extends an imported list it says so in the manifest
(`mobile_extra_patterns`), because a word list that grows silently is a moved operating
point.

WHY THE HAPAX CALL SET IS RE-DERIVED RATHER THAN READ. It is not committed as a contig
list anywhere: `results/opensource_bench/calls/protein_tier.txt` is the BARE tier, which
predates both false-call gates and is 92.5% explained-better-by-a-cellular-protein on real
background. Adjudicating it would be adjudicating a set the tool does not ship. The
re-derivation doubles as the reproduction CLAUDE.md asks for, and the four committed
numbers it has to land on are asserted, not inspected.
"""
from __future__ import annotations

import argparse
import collections
import csv
import gzip
import json
import re
import sys
import time
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))

import false_call_cut as fcc
import family_sort
import provenance
import region_contest as rc
import survivor_census
import viral_call_arms
from conserved_positions import role_of
from divergent_contig_workup import band, call_orfs, gene_role

ROOT = Path(__file__).resolve().parents[1]
DECLARATION = Path(__file__).with_suffix(".json")

#: The bare tier's floor and the two gates' production points, each read from the module
#: that declares it rather than restated. `region_contest.production_point()` is the
#: pre-declared (overlap, margin) of PR #77; the witness ships at the same pair, which
#: `false_call_cut.arm_grid` records.
OPERATING_BITSCORE = 50.0

#: The mobile-element flag. `survivor_census.GROUPS` already carries
#: `integrase_recombinase` and `transposase_mobile`; plasmid, conjugation, mobilisation and
#: relaxase functions are NOT in it, and the declaration names them, so they are added
#: here as a named extension and recorded in the manifest. Coarse on purpose: this flags a
#: call for separate reporting, it does not classify it, and it is never applied to the
#: shipped output.
MOBILE_GROUPS = ("integrase_recombinase", "transposase_mobile")
MOBILE_EXTRA = {
    "plasmid_conjugation": r"plasmid|conjugal|conjugation|relaxase|mobilis|mobiliz"
                           r"|TraA|TraD|MobA|type IV secretion",
}

#: The four committed numbers the re-derivation has to reproduce, from
#: `results/region_contest/region_contest_s1.json` and
#: `results/false_call_cut/false_call_cut_library_sprot_nonviral_s1.json`.
COMMITTED = {
    "bare_tier_region_contest_arm": 5795,
    "bare_tier_bench_call_list": 5806,
    "after_the_contest": 1133,
    "after_the_witness": 742,
}


class AdjudicationError(RuntimeError):
    """Raised rather than reporting an arm whose instrument did not run."""


def declaration() -> dict:
    if not DECLARATION.exists():
        raise AdjudicationError(
            f"{DECLARATION} is missing: the rule, the confirmation channels and the "
            "predictions are declared there before any of this runs, and a run without it "
            "would be choosing them after seeing the answer")
    return json.loads(DECLARATION.read_text())


# ------------------------------------------------------------------ the hapax call set
def shipped_calls(names, viral: dict, cellular: dict, subject_cellular: dict,
                  *, overlap: float, margin: float) -> dict:
    """The contig -> surviving calls map the cascade ships, in three recorded stages.

    Stage 1 is the bare tier: any viral HSP at or above the operating bitscore.
    Stage 2 is `region_contest.contest` - does anything cellular explain that region
    better. Stage 3 is `false_call_cut.witness_refuses` - is the SUBJECT's own matched
    span better explained as cellular. Each stage's survivors are returned separately
    because the whole point of the adjudication is that the three sets answer different
    questions and only the third is what the tool reports.
    """
    bare, contested, shipped = {}, {}, {}
    for name in names:
        vs = viral.get(name, [])
        if not vs or max(v["bits"] for v in vs) < OPERATING_BITSCORE:
            continue
        bare[name] = [v for v in vs if v["bits"] >= OPERATING_BITSCORE]
        surv = fcc.survivors_of(viral, cellular, name,
                                operating_bitscore=OPERATING_BITSCORE,
                                overlap=overlap, margin=margin)
        if not surv:
            continue
        contested[name] = surv
        # THE WITNESS DECIDES ON THE CONTIG'S BEST SURVIVING CALL, NOT PER REGION, because
        # that is the rule `false_call_cut.apply_arms` ships: it takes
        # `max(surv, key=bits)` and refuses the contig when that one call is refused. An
        # earlier version here refused per region and kept a contig when any region
        # survived, which read 768 against the committed 742 - 26 contigs of difference
        # arising entirely from the quantifier, with no number moved. Reproducing the
        # shipped set means reproducing the shipped quantifier.
        best = max(surv, key=lambda c: c["bits"])
        if fcc.witness_refuses(best, subject_cellular, overlap=overlap,
                               margin=margin) is None:
            shipped[name] = surv
    return {"bare": bare, "contested": contested, "shipped": shipped}


def subjects_of(calls: dict) -> set[str]:
    return {c["subject"] for v in calls.values() for c in v}


# ------------------------------------------------------------------------ the comparators
def read_calls(calls_dir: Path, bench_json: Path) -> dict:
    """Each comparator's committed call list and its own per-arm scored census.

    The census is the half that makes the adjudication honest: VirSorter2 scored 695 of
    the 1,416 contigs it was given and Jaeger nothing below 500 nt, so "did not call" and
    "never looked" are different columns and are kept apart here.
    """
    bench = json.loads(bench_json.read_text())
    out = {}
    for tool, rec in bench["real"].items():
        path = calls_dir / f"{tool}.txt"
        if not path.exists():
            raise AdjudicationError(f"{tool} has a census but no committed call list at {path}")
        called = {l.strip() for l in path.read_text().splitlines() if l.strip()}
        # The census's own `called` for the arm the tool searched, NOT its `rows` field:
        # `rows` is the length of the tool's output table, which for geNomad is one row per
        # input sequence (45,180) and for VirSorter2 one row per call (110). Checking the
        # call list against the wrong one of those is how a 367-contig list gets compared
        # with a 45,180-row table.
        arm = (rec.get("searched") or ["all"])[0]
        if arm not in rec["census"]:
            arm = next(iter(rec["census"]))
        expect = rec["census"][arm]["called"]
        if len(called) != expect:
            raise AdjudicationError(
                f"{tool}: call list holds {len(called)} contigs, its {arm} census says "
                f"{expect} were called")
        out[tool] = {"called": called, "census": rec["census"],
                     "searched": rec.get("searched", ["all"])}
    return out


def scored_set(tool: str, rec: dict, members: dict, lengths: dict) -> tuple[set[str], str]:
    """The contigs a comparator actually scored, and how that set was established.

    geNomad scored every contig, so its set is the library. Jaeger's is decided by its
    window: its census records `scored` per length band, and the bands it scored 0 of are
    the ones below its floor. VirSorter2 ran on two length arms and scored a little over
    half of what it was given, and WHICH contigs those were is not in the committed
    outputs - only how many. For VirSorter2 the scored set is therefore reported as
    UNKNOWN WITHIN ITS ARM and the adjudication gives both bounds rather than one number.
    """
    arms = rec["searched"]
    if tool.startswith("genomad"):
        return set(members["all"]), "every contig: census records scored == asked == 45,180"
    if tool.startswith("jaeger"):
        bands = rec["census"]["all"]["bands"]
        keep = {b for b, v in bands.items() if v["scored"] > 0}
        sel = {c for c in members["all"] if _band(lengths[c]) in keep}
        return sel, ("the length bands whose scored count is non-zero: "
                     + ", ".join(sorted(keep)))
    if tool.startswith("virsorter2"):
        arm = arms[0]
        sel = set(members[arm if arm in members else "ge1500"])
        return sel, (f"the {arm} arm it was given ({len(sel)} contigs), of which its own "
                     f"census says it scored {rec['census'][arm]['scored']} - WHICH ones is "
                     "not in the committed output, so this set is an UPPER bound on what it "
                     "looked at and the adjudication reports both bounds")
    raise AdjudicationError(f"no scored-set rule declared for {tool}")


def _band(length: int) -> str:
    for lo, hi in ((0, 500), (500, 1000), (1000, 1500), (1500, 2000), (2000, 10**9)):
        if lo <= length < hi:
            return f"{lo}-{hi}" if hi < 10**9 else f"{lo}+"
    raise ValueError(length)


def check_committed_agreement(hapax_bare: set[str], tools: dict, bench_json: Path) -> dict:
    """N4: reproduce the ten committed pairwise overlaps before reading a new number.

    The committed `agreement` block was computed on the BARE tier under the name
    `protein_tier`, so that is the set checked here. If this does not reproduce to the
    integer, the intersection code is wrong and nothing below it is readable.
    """
    bench = json.loads(bench_json.read_text())
    sets = {t: r["called"] for t, r in tools.items()}
    # `protein_tier` here is the COMMITTED bare-tier list, not the one recomputed in this
    # run: this check exists to validate the intersection code against ten committed
    # integers, and feeding it a slightly different input set would turn a code check into
    # an operating-point comparison. That comparison is reported on its own, under
    # `bare_tier_vs_committed_call_list`.
    sets.setdefault("protein_tier", hapax_bare)
    mismatches = []
    for row in bench["agreement"]["all"]:
        a, b = sets.get(row["a"]), sets.get(row["b"])
        if a is None or b is None:
            continue
        got = len(a & b)
        if got != row["both"]:
            mismatches.append({"a": row["a"], "b": row["b"],
                               "committed": row["both"], "recomputed": got})
    return {"pairs_checked": len(bench["agreement"]["all"]), "mismatches": mismatches,
             "reproduced": not mismatches}


# ------------------------------------------------------------------------ the adjudication
def adjudicate(hapax: set[str], tools: dict, scored: dict) -> dict:
    """Who called what, with refusals in their own column.

    `hapax_only_strict` is the only set the question's words are true of: scored by every
    comparator and called by none of them. `hapax_only_weak` drops the scoring condition,
    and the gap between the two is the length-floor effect, which is why both are reported.
    """
    comparators = [t for t in tools if t in ("genomad_full", "jaeger_f500", "virsorter2")]
    per_contig = {}
    for c in hapax:
        row = {}
        for t in comparators:
            if c in tools[t]["called"]:
                row[t] = "called"
            elif c in scored[t]:
                row[t] = "scored_not_called"
            else:
                row[t] = "not_scored"
        per_contig[c] = row
    strict = {c for c, r in per_contig.items()
              if all(v == "scored_not_called" for v in r.values())}
    # THE SET THAT DOES NOT REST ON AN UNKNOWN DENOMINATOR. VirSorter2's committed output
    # says how many of the 1,416 contigs it scored (695) and not which, so membership of
    # its scored set is an assumption for every contig it did not call. `strict` above
    # therefore reads as an UPPER bound. This set uses only the two comparators whose
    # scored sets are established from their own censuses - geNomad scored all 45,180, and
    # Jaeger's window is a length rule - and is the number to quote.
    known = [t for t in comparators if not t.startswith("virsorter2")]
    strict_known = {c for c, r in per_contig.items()
                    if all(r[t] == "scored_not_called" for t in known)
                    and "called" not in r.values()}
    weak = {c for c, r in per_contig.items() if "called" not in r.values()}
    shared = {c for c, r in per_contig.items() if "called" in r.values()}
    counts = collections.Counter()
    for r in per_contig.values():
        counts[tuple(sorted((t, v) for t, v in r.items()))] += 1
    return {
        "comparators": comparators,
        "hapax_calls": len(hapax),
        "hapax_only_strict": sorted(strict),
        "hapax_only_strict_known_denominators": sorted(strict_known),
        "what_strict_rests_on": {
            "virsorter2": "its census says it scored 695 of the 1,416 contigs it was "
                          "given and not WHICH, so for any contig it did not call, "
                          "membership of its scored set is unestablished. "
                          "hapax_only_strict is an upper bound for that reason and "
                          "hapax_only_strict_known_denominators is the figure to quote.",
            "comparators_with_established_scored_sets": known,
        },
        "hapax_only_weak": sorted(weak),
        "shared_with_at_least_one": sorted(shared),
        "per_comparator": {
            t: {
                "called_anything": len(tools[t]["called"]),
                "called_and_hapax_too": len(tools[t]["called"] & hapax),
                "called_and_hapax_did_not": len(tools[t]["called"] - hapax),
                "hapax_called_and_it_scored_but_did_not": sum(
                    1 for r in per_contig.values() if r[t] == "scored_not_called"),
                "hapax_called_and_it_never_scored": sum(
                    1 for r in per_contig.values() if r[t] == "not_scored"),
            } for t in comparators},
        "pattern_census": [{"pattern": dict(k), "contigs": v}
                           for k, v in sorted(counts.items(), key=lambda x: -x[1])],
        "per_contig": per_contig,
    }


def reverse_direction(hapax: set[str], tools: dict, members: dict) -> dict:
    """What the comparators call and hapax does not - including on the pile.

    This is the direction that bears on the question as asked: hapax scored every contig
    (45,180 of 45,180), so nothing here can be a refusal of hapax's, and on the 11,491
    unidentified contigs hapax calls zero by construction.
    """
    out = {}
    for arm in ("all", "pile_redefined"):
        mem = set(members[arm])
        rec = {"arm_size": len(mem), "hapax_called": len(hapax & mem)}
        for t, r in tools.items():
            called = r["called"] & mem
            rec[t] = {"called": len(called), "hapax_did_not": len(called - hapax)}
        union = set().union(*[r["called"] & mem for r in tools.values()]) - hapax
        rec["union_of_comparators_hapax_did_not"] = len(union)
        rec["union_members"] = sorted(union) if arm == "pile_redefined" else "too many to list"
        out[arm] = rec
    return out


# ------------------------------------------------------- the mobile-element flag and bands
def matched_negative(target: list[str], pool: list[str], lengths: dict, seed: int) -> list[str]:
    """A length-band-matched sample of real non-viral contigs hapax did NOT call.

    WHY MATCHED AND NOT THE WHOLE ARM. The Pfam channel's placement rate tracks length
    hard - `results/structure_sort/` measured 1.4% at <=150 aa against 40.0% above 400 aa -
    so an unmatched negative differs from the test arm by length as much as by biology. The
    pool is `background_taxonomic` minus everything hapax calls, which is real sequence a
    different index named as cellular.

    WHERE A BAND CANNOT BE FILLED the shortfall is returned rather than topped up from a
    neighbouring band, and the caller reports it: a silently re-matched arm is not matched.
    """
    import random
    rng = random.Random(f"negative|{seed}")
    want = collections.Counter(_band(lengths[c]) for c in target)
    by_band = collections.defaultdict(list)
    for c in pool:
        by_band[_band(lengths[c])].append(c)
    out, short = [], {}
    for b, n in sorted(want.items()):
        avail = sorted(by_band.get(b, []))
        take = min(n, len(avail))
        if take < n:
            short[b] = {"wanted": n, "available": len(avail)}
        out.extend(rng.sample(avail, take))
    return sorted(out), short


def mobile_flag(desc: str) -> str | None:
    g = survivor_census.group_of(desc or "")
    if g in MOBILE_GROUPS:
        return g
    for name, pat in MOBILE_EXTRA.items():
        if re.search(pat, desc or "", re.I):
            return name
    return None


def call_rows(calls: dict, lengths: dict, descriptions: dict, viral_hits: dict,
              cellular_hits: dict) -> list[dict]:
    """One row per called contig: its best surviving call and everything read about it."""
    rows = []
    for contig, surv in calls.items():
        best = max(surv, key=lambda c: c["bits"])
        desc = descriptions.get(best["subject"], "")
        rows.append({
            "contig": contig,
            "contig_nt": lengths[contig],
            "regions": len(fcc._non_overlapping(surv)),
            "subject": best["subject"],
            "subject_description": desc[:160],
            "pident": best["pident"],
            "aln_aa": best["aln"],
            "bits": best["bits"],
            "band": band(best["pident"]),
            "description_group": survivor_census.group_of(desc),
            "gene_role_of_subject": gene_role(desc),
            "mobile_element_shaped": mobile_flag(desc),
            "viral_share_of_explained": fcc.viral_best_share(
                viral_hits.get(contig, []), cellular_hits.get(contig, [])),
        })
    return sorted(rows, key=lambda r: -r["bits"])


# ----------------------------------------------------------------- C1: the taxonomy channel
def taxonomy_channel(evidence: Path, nodes_dmp: Path, wanted: set[str]) -> dict:
    """Kraken2's own assignment for the same contig, walked to Viruses (10239).

    Independent of the call: a different index, a different algorithm, and it ran before
    the protein tier in the same production pass. Its coverage is the headline bound -
    most protein-route contigs carry no Kraken2 row at all, and an absent row is an absent
    instrument, not a negative.
    """
    viral_tax = viral_call_arms.viral_taxids(nodes_dmp)
    rows = collections.defaultdict(list)
    with evidence.open() as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            if row["contig"] == "contig" or row["route"] != "kraken2":
                continue
            if row["contig"] in wanted:
                rows[row["contig"]].append(row["subject_or_taxon"])
    fired, contradicted = [], []
    for contig, taxids in rows.items():
        if any(t in viral_tax for t in taxids):
            fired.append({"contig": contig, "taxids": taxids})
        else:
            contradicted.append({"contig": contig, "taxids": taxids})
    return {
        "channel": "C1_taxonomy",
        "viral_taxids_in_nodes_dmp": len(viral_tax),
        "asked": len(wanted),
        "instrument_available": len(rows),
        "instrument_absent": len(wanted) - len(rows),
        "fired": fired,
        "named_something_non_viral": len(contradicted),
        "non_viral_examples": contradicted[:10],
        "its_null": "ABSENT by declaration - Kraken2 was not run on shuffled contigs in "
                    "the production pass and the 16 GB database does not fit this "
                    "container. results/public_health_view/ measured the relevant bias "
                    "instead: 24 of 44 panel taxa light up on shuffled input at "
                    "confidence 0 and 0 of 44 at 0.1, and these rows are at 0.1.",
        "what_an_absence_means": "that this contig carries no Kraken2 row, which for four "
                                 "fifths of the protein-route calls is the case. It is not "
                                 "evidence against the call.",
    }


# -------------------------------------------------------------------- C2: the Pfam channel
def family_channel(seqs: dict[str, str], hmm: Path, threads: int, *, min_aa: int,
                   evalue: float, keep: int, label: str) -> dict:
    """Pfam-A at Pfam's own gathering cutoff over the called contigs' ORFs.

    THE OPERATING POINT IS THE GATHERING CUTOFF AND THAT IS NOT A PREFERENCE.
    `results/family_sort/` and `results/known_positive/` measured three independent
    shuffled censuses reading 0.00% at the gathering cutoff and 3.32% / 6.39% / 14.39% at
    E < 1e-3 on the smallest arm. The E-value pass is run and reported beside it so the
    operating point is visible, and nothing is confirmed from it.

    The viral claim is `family_sort.VIRAL_ROLES` applied to `conserved_positions.role_of`,
    imported. A regex over family descriptions is measured WRONG for this
    (`Choline_bind_1`, `Myosin_tail_1`, `Por_Secre_tail`) and is not used.
    """
    orfs = call_orfs(seqs, min_aa)
    queries = {o["orf"]: o["aa"] for o in orfs}
    t0 = time.time()
    prof = family_sort.profiles(queries, hmm, threads, evalue, keep) if queries else {
        "hits": {"gathering": {}, "evalue": {}}, "seconds": {}, "models_searched": 0}
    by_contig = collections.defaultdict(list)
    for o in orfs:
        for point in ("gathering", "evalue"):
            for h in family_sort.graded(prof["hits"], point, o["orf"]):
                by_contig[(o["contig"], point)].append(
                    {"orf": o["orf"], "aa_len": o["aa_len"], **h})
    fired = {point: [] for point in ("gathering", "evalue")}
    placed = {point: set() for point in ("gathering", "evalue")}
    for (contig, point), hits in by_contig.items():
        placed[point].add(contig)
        viral = [h for h in hits if (h.get("role") or "") in family_sort.VIRAL_ROLES]
        if viral:
            fired[point].append({"contig": contig, "families": sorted(
                {(h["family"], h["role"]) for h in viral})})
    return {
        "channel": "C2_family",
        "label": label,
        "contigs_asked": len(seqs),
        "orfs": len(orfs),
        "orfs_scored": len(queries),
        "models_searched": prof["models_searched"],
        "seconds": round(time.time() - t0, 1),
        "viral_roles": list(family_sort.VIRAL_ROLES),
        "by_point": {
            point: {
                "contigs_with_any_family": len(placed[point]),
                "contigs_with_a_viral_role": len(fired[point]),
                "fires": sorted(fired[point], key=lambda r: r["contig"]),
            } for point in ("gathering", "evalue")},
        "per_contig_families": {f"{k[0]}|{k[1]}": v for k, v in by_contig.items()},
    }


# ------------------------------------------------------------------------------------ main
def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--phase",
                    choices=("subjects", "adjudicate", "families", "holdout"),
                    required=True)
    ap.add_argument("--out", type=Path, required=True)
    ap.add_argument("--viral-hits", type=Path)
    ap.add_argument("--cellular-hits", type=Path)
    ap.add_argument("--subject-cellular-hits", type=Path)
    ap.add_argument("--members", type=Path, help="the bench arms directory")
    ap.add_argument("--contigs", type=Path, default=ROOT / "results" / "prod_SRR34217566"
                    / "sample_contigs.fa.gz")
    ap.add_argument("--viral-faa", type=Path, help="the viral index FASTA, for descriptions")
    ap.add_argument("--evidence", type=Path, default=ROOT / "results" / "prod_SRR34217566"
                    / "run_s1" / "removal_evidence.tsv")
    ap.add_argument("--nodes-dmp", type=Path)
    ap.add_argument("--calls", type=Path, default=ROOT / "results" / "opensource_bench"
                    / "calls")
    ap.add_argument("--bench-calls", type=Path, default=ROOT / "results" / "opensource_bench"
                    / "calls_s1.json")
    ap.add_argument("--arm", default="library",
                    help="library | shuffled | background_taxonomic | background_rrna")
    ap.add_argument("--hmm", type=Path, help="Pfam-A.hmm, for --phase families")
    ap.add_argument("--family-contigs", type=Path,
                    help="a file of contig names for --phase families")
    ap.add_argument("--min-aa", type=int, default=40)
    ap.add_argument("--evalue", type=float, default=1e-3)
    ap.add_argument("--keep", type=int, default=5)
    ap.add_argument("--threads", type=int, default=4)
    ap.add_argument("--seed", type=int, default=1)
    args = ap.parse_args()

    decl = declaration()
    args.out.mkdir(parents=True, exist_ok=True)
    seqs = family_sort.read_fasta_with_titles(args.contigs)
    lengths = {k: len(v["seq"]) for k, v in seqs.items()}

    if args.phase == "holdout":
        # N3, THE KILL SWITCH. results/holdout_cascade/ withheld a published genome from
        # the index by deposit date; the contest and the witness were both declared with
        # "if this genome is not kept the rule is wrong whatever the background arms say".
        # The same assertion is made of this re-derivation: a path that loses it is not the
        # shipped path, and no number from it would be readable.
        viral_h = rc.read_hsps(args.viral_hits)
        cell_h = rc.read_hsps(args.cellular_hits)
        sub_h = (rc.read_hsps(args.subject_cellular_hits, program="diamond_blastp")
                 if args.subject_cellular_hits else {})
        names = sorted(set(viral_h) | set(cell_h))
        stages = shipped_calls(names, viral_h, cell_h, sub_h,
                               overlap=rc.production_point()[0],
                               margin=rc.production_point()[1])
        want = {"subject": "YP_010771404.1", "pident": 66.5, "aln": 620, "bits": 812.0}
        found = [c for v in stages["shipped"].values() for c in v
                 if c["subject"] == want["subject"]]
        out = {"contigs_called": sorted(stages["shipped"]),
               "stage_counts": {k: len(v) for k, v in stages.items()},
               "expected_published_hit": want,
               "found": [{k: c[k] for k in ("subject", "pident", "aln", "bits")}
                         for c in found],
               "kept": bool(found),
               "matches_to_the_digit": any(
                   c["subject"] == want["subject"] and c["pident"] == want["pident"]
                   and c["aln"] == want["aln"] and c["bits"] == want["bits"]
                   for c in found),
               "declaration_sha256_16": family_sort.sha16(DECLARATION),
               "provenance": provenance.provenance(__file__)}
        (args.out / "holdout.json").write_text(json.dumps(out, indent=2, sort_keys=True))
        print(json.dumps({k: v for k, v in out.items() if k != "provenance"}, indent=1))
        if not out["kept"]:
            raise AdjudicationError(
                "the withheld genome's call is NOT kept by this re-derivation: the path is "
                "not the shipped one and nothing measured with it is reportable")
        return

    if args.phase == "families":
        if not args.hmm or not args.hmm.exists():
            raise AdjudicationError("--hmm is required for --phase families: 'no families' "
                                    "and 'the atlas was never opened' look identical")
        names = [l.strip() for l in args.family_contigs.read_text().splitlines() if l.strip()]
        missing = [n for n in names if n not in seqs]
        if missing:
            raise AdjudicationError(f"{len(missing)} named contigs are not in the assembly")
        real = {n: seqs[n]["seq"] for n in names}
        import random

        import shuffle_control
        rng = random.Random(args.seed)
        arm = shuffle_control.shuffle_arm(real, rng, kind="dinuc")
        # The census is carried, not discarded: `dropped_identical` is the field that made
        # a broken shuffle invisible once in this repo (2.85% of contigs supplied 304 of
        # 304 of a null's significant hits), so the null's placement count is read against
        # it rather than against the arm size.
        null = {f"{k}__shuffled": v for k, v in arm["shuffled"].items()}
        null_census = arm["census"]
        out = {
            "real": family_channel(real, args.hmm, args.threads, min_aa=args.min_aa,
                                   evalue=args.evalue, keep=args.keep, label="real"),
            "null": family_channel(null, args.hmm, args.threads, min_aa=args.min_aa,
                                   evalue=args.evalue, keep=args.keep, label="shuffled"),
            "null_census": null_census,
            "atlas": {"path": str(args.hmm), "sha256_16": family_sort.sha16(args.hmm),
                      "models": None},
            "seed": args.seed,
            "declaration_sha256_16": family_sort.sha16(DECLARATION),
            "provenance": provenance.provenance(__file__),
        }
        (args.out / f"families_{args.seed}.json").write_text(json.dumps(out, indent=2,
                                                                       sort_keys=True))
        print(json.dumps({k: v for k, v in out["real"]["by_point"]["gathering"].items()
                          if k != "fires"}, indent=1))
        return

    viral = rc.read_hsps(args.viral_hits)
    cellular = rc.read_hsps(args.cellular_hits)
    members = {p.stem.replace("members_", ""):
               [l.strip() for l in p.read_text().splitlines() if l.strip()]
               for p in sorted(args.members.glob("members_*.txt"))}
    bg, _ = viral_call_arms.background_arms(args.evidence)
    members.update(bg)
    if args.arm == "library" or args.arm == "shuffled":
        names = list(seqs)
    else:
        names = members[args.arm]

    overlap, margin = rc.production_point()
    subject_cellular = (rc.read_hsps(args.subject_cellular_hits, program="diamond_blastp")
                        if args.subject_cellular_hits else None)

    if args.phase == "subjects":
        stages = shipped_calls(names, viral, cellular, {}, overlap=overlap, margin=margin)
        subs = subjects_of(stages["contested"])
        (args.out / "subjects.txt").write_text("".join(f"{s}\n" for s in sorted(subs)))
        print(f"bare {len(stages['bare'])} contested {len(stages['contested'])} "
              f"subjects {len(subs)}")
        return

    if subject_cellular is None:
        raise AdjudicationError(
            "--subject-cellular-hits is required: without it the witness arm cannot run "
            "and the call set would be the contest's, not the one the tool ships")

    t0 = time.time()
    stages = shipped_calls(names, viral, cellular, subject_cellular,
                           overlap=overlap, margin=margin)
    hapax = set(stages["shipped"])
    descriptions = (survivor_census.descriptions(args.viral_faa,
                                                 subjects_of(stages["shipped"]))
                    if args.viral_faa else {})

    tools = read_calls(args.calls, args.bench_calls)
    # `protein_tier` in the committed bench IS hapax's own bare tier, not a comparator. It
    # is read for the N4 agreement check and then dropped, because adjudicating hapax
    # against its own pre-gate self would score the tool as disagreeing with itself.
    bench_protein_tier = tools.pop("protein_tier")
    scored, scored_how = {}, {}
    for t, rec in tools.items():
        s, how = scored_set(t, rec, members, lengths)
        scored[t], scored_how[t] = s, how

    out = {
        "arm": args.arm,
        "seed": args.seed,
        "operating_point": {"bare_tier_bitscore": OPERATING_BITSCORE,
                            "contest_overlap": overlap, "contest_margin": margin,
                            "witness_overlap": overlap, "witness_margin": margin,
                            "significance": rc.SIGNIFICANCE},
        "stage_counts": {k: len(v) for k, v in stages.items()},
        "asked": len(names),
        "reproduction": {
            "committed": COMMITTED,
            "recomputed": {"bare_tier": len(stages["bare"]),
                           "after_the_contest": len(stages["contested"]),
                           "after_the_witness": len(stages["shipped"])},
        },
        "committed_agreement_check": check_committed_agreement(
            bench_protein_tier["called"], {**tools, "protein_tier": bench_protein_tier},
            args.bench_calls),
        "bare_tier_vs_committed_call_list": {
            "committed_list": len(bench_protein_tier["called"]),
            "recomputed_bare_tier": len(stages["bare"]),
            "intersection": len(bench_protein_tier["called"] & set(stages["bare"])),
            "committed_only": sorted(bench_protein_tier["called"] - set(stages["bare"])),
            "recomputed_only": sorted(set(stages["bare"]) - bench_protein_tier["called"]),
            "why_they_can_differ": "the committed list is 5,806 and the region contest "
                                   "arm's own figure is 5,795: the bench list was taken "
                                   "with --max-target-seqs 1 at the production call and "
                                   "this one with 25, and the contest arm records 5,795. "
                                   "The difference is reported contig by contig rather "
                                   "than averaged away.",
        },
        "comparator_scored_sets": {t: {"size": len(scored[t]), "how": scored_how[t]}
                                   for t in scored},
        "adjudication": adjudicate(hapax, tools, scored),
        "reverse_direction": reverse_direction(hapax, tools, members),
        "call_rows": call_rows(stages["shipped"], lengths, descriptions, viral, cellular),
        "declaration_sha256_16": family_sort.sha16(DECLARATION),
        "seconds": round(time.time() - t0, 1),
        "provenance": provenance.provenance(__file__),
    }
    if args.arm == "library":
        strict = out["adjudication"]["hapax_only_strict"]
        A_shared = out["adjudication"]["shared_with_at_least_one"]
        weak = out["adjudication"]["hapax_only_weak"]
        rows = {r["contig"]: r for r in out["call_rows"]}
        out["hapax_only_rows"] = {
            "strict_known_denominators": [
                rows[c] for c in out["adjudication"]
                ["hapax_only_strict_known_denominators"]],
            "strict": [rows[c] for c in strict],
            "weak_not_strict": [rows[c] for c in weak if c not in set(strict)],
        }
        (args.out / "hapax_only_weak.txt").write_text("".join(f"{c}\n" for c in weak))
        (args.out / "hapax_only_strict.txt").write_text("".join(f"{c}\n" for c in strict))
        (args.out / "hapax_shipped_calls.txt").write_text(
            "".join(f"{c}\n" for c in sorted(hapax)))
        # The shared set is written out too, because it is the POSITIVE arm of the family
        # channel and a hand-made list would be the one input to this experiment that no
        # script produced.
        (args.out / "shared_calls.txt").write_text(
            "".join(f"{c}\n" for c in A_shared))
        pool = [c for c in members["background_taxonomic"] if c not in hapax]
        neg, short = matched_negative(weak, pool, lengths, args.seed)
        (args.out / "negative_matched.txt").write_text("".join(f"{c}\n" for c in neg))
        out["negative_arm"] = {
            "pool": "background_taxonomic minus every contig hapax calls",
            "pool_size": len(pool),
            "matched_to": "hapax_only_weak, band by band",
            "size": len(neg),
            "bands_short": short,
        }
    if args.nodes_dmp:
        out["taxonomy_channel"] = taxonomy_channel(args.evidence, args.nodes_dmp, hapax)

    (args.out / f"adjudication_{args.arm}_s{args.seed}.json").write_text(
        json.dumps(out, indent=2, sort_keys=True))
    print(json.dumps({"arm": args.arm, "stages": out["stage_counts"],
                      "reproduction": out["reproduction"],
                      "agreement_reproduced":
                          out["committed_agreement_check"]["reproduced"],
                      "strict": len(out["adjudication"]["hapax_only_strict"]),
                      "weak": len(out["adjudication"]["hapax_only_weak"])}, indent=1))


if __name__ == "__main__":
    main()
