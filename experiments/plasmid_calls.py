#!/usr/bin/env python3
"""Why hapax calls real plasmid fragments viral, and what closes the gap.

WHAT THIS MEASURES. `results/public_bench/` reports hapax calling 18.9% of 995 real plasmid
fragments viral against geNomad's 0.6%, and says in its own claim 7 that the figure is ONE
RULE BEHIND what ships: the subject witness of `results/false_call_cut/` was never run on
that arm. This script reproduces that column from scratch, finishes it with the shipped
rule, diagnoses what the survivors are, and measures the four arms pre-declared in
`experiments/plasmid_calls.json` - on the negative arm and on every positive arm at once,
because an arm that buys plasmid specificity with DNA phage retention is the trade this
project refuses by construction.

THE REPRODUCTION IS A PREFLIGHT, NOT A COURTESY. `--expect` asserts the published four
numbers (995 asked, 377 called before the contest, 188 after, 0 shuffled) before any arm is
read. A staging difference that moves the fragment draw - and one did, during this run's own
staging: passing `--bands 1500 3000` to `public_bench_sets.py` instead of its default list
advances the shared RNG and gives 997 fragments rather than 995 - would otherwise produce a
plausible table about a different population.

NOTHING HERE RE-DERIVES THE RULE. `region_contest.contest` decides every call,
`region_contest.production_point` supplies the operating point, `false_call_cut.witness_refuses`
and `false_call_cut.viral_best_share` supply arms B and C of that declaration, and
`comparators.build` supplies both cellular comparators. The arms differ in WHAT is offered as
a rival, not in the rule.
"""
from __future__ import annotations

import argparse
import collections
import gzip
import json
import re
import subprocess
import sys
import time
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))

import false_call_cut as fcc
import provenance
import region_contest as rc
import search_hits

DECL = Path(__file__).resolve().parent / "plasmid_calls.json"

#: The rival sets an arm may be given, and the declaration key that names each. A comparator
#: this script does not know raises rather than being searched: the fallback is the bug.
COMPARATORS = ("cellular_name", "cellular_taxonomy", "cellular_as_shipped",
               "plasmid_full", "plasmid_heldout")

#: Arm D's vocabulary, read from the declaration rather than typed here.
MOBILE_WORDS_KEY = "D_mobile_element_name"

#: What counts as a virion gene when the "probably not error" stratum is cut out. A name
#: test on the RefSeq description, and nothing more - it is a stratification, never a rule.
VIRION_WORDS = ("terminase", "capsid", "portal", "tail", "head", "baseplate", "virion",
                "major coat", "tape measure", "scaffolding")


def declaration() -> dict:
    if not DECL.exists():
        raise SystemExit(
            f"{DECL.name} is missing, so this run has no declared arms, thresholds or "
            f"predictions and would be choosing its operating points after seeing the "
            f"result. There is no default.")
    return json.loads(DECL.read_text())


def mobile_words() -> tuple[str, ...]:
    """Arm D's word list, parsed out of the declared rule sentence."""
    sentence = declaration()["the_arms"][MOBILE_WORDS_KEY]["the_rule"]
    tail = sentence.split("names a mobile element:", 1)[1]
    words = tuple(w.strip().strip(".").lower() for w in tail.replace("/", ",").split(","))
    words = tuple(w for w in words if w)
    if len(words) < 5:
        raise SystemExit(f"arm D's word list parsed to {words}, which is not the declared "
                         f"vocabulary; a silently short list would read as the class being "
                         f"small")
    return words


def deflines(faa: Path, wanted: set[str]) -> dict[str, str]:
    """The RefSeq description of each named subject, for the strata and for arm D."""
    out: dict[str, str] = {}
    opener = gzip.open if faa.suffix == ".gz" else open
    with opener(faa, "rt") as fh:
        for line in fh:
            if line.startswith(">"):
                acc = line[1:].split()[0]
                if acc in wanted:
                    out[acc] = line[1:].strip()
    return out


def search(diamond: Path, db: Path, query: Path, out: Path, *, threads: int) -> float:
    """One DIAMOND blastx, cached on its output path so a stage can be re-entered."""
    if out.exists() and out.stat().st_size >= 0:
        return 0.0
    t0 = time.time()
    tmp = out.with_suffix(".partial")
    # THE FLAGS ARE THE PUBLISHED RUN'S FLAGS, deliberately. `public_bench_tools.py`
    # searches the viral side with `--evalue 10 --sensitive` and no `--max-target-seqs`,
    # and `public_bench_contest.py` searches the cellular side the same way. Adding
    # `--max-target-seqs 0` to one side here would make the rival set deeper than the
    # viral side's and move the baseline off the 18.9% this arm has to reproduce before
    # anything else can be read. `results/dna_gap/` records the opposite preference for a
    # run where BOTH sides can be set; this run is pinned to the published one.
    subprocess.run([str(diamond), "blastx", "--db", str(db), "--query", str(query),
                    "--out", str(tmp), *search_hits.outfmt_args(diamond=True),
                    "--evalue", "10", "--sensitive",
                    "--quiet", "--threads", str(threads)], check=True)
    tmp.rename(out)
    return round(time.time() - t0, 1)


def leak_census(plasmid_hits: dict, names: list[str]) -> dict:
    """The share of an arm whose best plasmid hit is near-exact.

    `results/public_bench/` defines the near-exact class as >=95% identity over >=50 aligned
    residues - the index holding the query's own protein rather than a homologue. The same
    definition is applied here to the plasmid comparator, because a rate measured against an
    index that contains the negatives' own records is not the rate the tool would read on a
    plasmid nobody has deposited.
    """
    near = asked_with_hit = 0
    for n in names:
        hs = plasmid_hits.get(n, [])
        if not hs:
            continue
        asked_with_hit += 1
        if any(h["pident"] >= 95.0 and h["aln"] >= 50 for h in hs):
            near += 1
    return {"asked": len(names), "with_any_plasmid_hit": asked_with_hit,
            "near_exact": near,
            "near_exact_share_of_asked": round(near / len(names), 6) if names else None,
            "definition": ">=95% identity over >=50 aligned residues, the leak class "
                          "results/public_bench/ defines"}


def calls(names, viral, rivals, *, overlap, margin, operating_bitscore) -> dict[str, list]:
    """Contig -> surviving regions, for one rival set. The rule, imported, unchanged."""
    out = {}
    for n in names:
        vs = viral.get(n, [])
        if not vs or max(v["bits"] for v in vs) < operating_bitscore:
            continue
        surv = rc.contest(vs, rivals.get(n, []), overlap=overlap, margin=margin,
                          operating_bitscore=operating_bitscore)["survivors"]
        if surv:
            out[n] = surv
    return out


def near_exact_only(subject_hits: dict, *, min_pident: float, min_aln: int) -> dict:
    """The witness table restricted to near-exact rows: the same gene, not the same fold.

    Arm F. The floor is the near-exact class `results/public_bench/` already defines - >=95%
    identity over >=50 aligned residues - and the reason the arm exists is that arm E's
    census showed 11,235 of 17,853 viral subjects have SOME plasmid homologue, so "has a
    better plasmid explanation" is not selective. Restricting the witness to rows that say
    the viral record and the plasmid record hold the same gene is.
    """
    out = {}
    for subj, hits in subject_hits.items():
        keep = [h for h in hits if h["pident"] >= min_pident and h["aln"] >= min_aln]
        if keep:
            out[subj] = keep
    return out


def witness_kept(surv: dict[str, list], subject_cellular: dict, *, fallback: bool,
                 overlap: float, margin: float) -> tuple[set[str], dict]:
    """The contigs the subject witness keeps, as it ships and as it was first measured.

    `fallback=True` is production (`viral_calls.calls_from_rows(witness_fallback=True)`): the
    witness is asked about every surviving row and the contig stands if any survives.
    `fallback=False` is the argmax-only form `results/false_call_cut/` measured, kept so the
    difference between the two is a number here rather than an inference.
    """
    kept, census = set(), collections.Counter()
    for name, rows in surv.items():
        ordered = sorted(rows, key=lambda r: -r["bits"])
        if not fallback:
            ordered = ordered[:1]
        for row in ordered:
            call = {"subject": row["subject"], "ss": row["ss"], "se": row["se"],
                    "bits": row["bits"]}
            if fcc.witness_refuses(call, subject_cellular, overlap=overlap,
                                   margin=margin) is None:
                kept.add(name)
                census["kept"] += 1
                break
        else:
            census["refused: every surviving row's subject has a better cellular "
                   "explanation"] += 1
    return kept, dict(census)


def strata(surv: dict[str, list], defl: dict[str, str]) -> dict:
    """What the survivors ARE: the virion-gene stratum, the mobile-element stratum, the rest.

    Reported apart and never pooled into one error rate. A plasmid record carrying a phage's
    terminase and capsid is a phage-plasmid and genuinely contains viral protein, so counting
    it as a false call would be the control being wrong rather than the tool.
    """
    words = mobile_words()
    out = collections.Counter()
    per_contig = {}
    products = collections.Counter()
    for name, rows in surv.items():
        best = max(rows, key=lambda r: r["bits"])
        d = defl.get(best["subject"], "")
        product = d.split(" ", 1)[1].split(" [")[0] if " " in d else d
        products[product] += 1
        low = product.lower()
        klass = ("virion_gene" if any(w in low for w in VIRION_WORDS) else
                 "mobile_element" if any(w in low for w in words) else
                 "hypothetical" if "hypothetical" in low or "putative protein" in low
                 else "other")
        out[klass] += 1
        per_contig[name] = {"subject": best["subject"], "product": product,
                            "class": klass, "bits": best["bits"]}
    return {"classes": dict(out), "products": dict(products.most_common()),
            "per_contig": per_contig}


def nucleic_acid_class(arm: str, names: list[str], labels: dict) -> dict[str, str]:
    """name -> RNA / DNA / RT / unlabelled, per the ICTV VMR family composition.

    WHY EVERY ARM IS SPLIT. The whole margin over the published tools is an RNA margin and
    both existing gates charge their whole bill to DNA (`results/dna_gap/`): 12.5 points of
    DNA retention against 0.0 of RNA. A pooled retention number here would average two
    effects that point in opposite directions, which is the defect CLAUDE.md names for
    pair-symmetric fields and which applies to any rule asking "does a cellular protein
    explain this better".
    """
    out = {}
    for n in names:
        if arm.startswith("nonrefseq_"):
            group = arm.split("nonrefseq_", 1)[1].split("_b")[0]
            out[n] = {"RNA": "RNA", "dsDNAphage": "DNA", "NCLDV": "DNA",
                      "ssDNA": "DNA", "lavidaviridae": "DNA"}.get(group, "unlabelled")
            continue
        acc = n.split("|")[0].split(".")[0]
        out[n] = (labels.get(acc) or {}).get("class", "unlabelled")
    return out


def arm_pass(arm: str, names: list[str], viral: dict, rivals: dict[str, dict],
             subject_cellular: dict, defl_faa: Path, klass: dict[str, str], *,
             overlap: float, margin: float,
             operating_bitscore: float, control_margin: float,
             subject_plasmid: dict | None = None,
             conjunctions: list[list[str]] | None = None) -> dict:
    """Every declared arm over one arm's contigs, each measured alone against the baseline."""
    base = calls(names, viral, rivals["cellular_name"], overlap=overlap, margin=margin,
                 operating_bitscore=operating_bitscore)
    before = sum(1 for n in names
                 if viral.get(n) and max(v["bits"] for v in viral[n]) >= operating_bitscore)
    res: dict = {"asked": len(names), "called_before_the_contest": before,
                 "contest_baseline_called": len(base),
                 "contest_baseline_rate": round(len(base) / len(names), 6) if names else None,
                 "arms": {}}

    wanted = {max(r, key=lambda x: x["bits"])["subject"] for r in base.values()}
    defl = deflines(defl_faa, wanted) if wanted else {}
    res["strata_of_the_contest_survivors"] = strata(base, defl) if base else {}

    by_class = collections.Counter(klass.values())
    res["asked_by_class"] = dict(by_class)
    res["contest_baseline_called_by_class"] = dict(
        collections.Counter(klass.get(n, "unlabelled") for n in base))

    def record(key: str, kept: set[str], note: str) -> None:
        lost = sorted(set(base) - kept)
        res["arms"][key] = {
            "removed": len(lost), "called_after": len(kept),
            "rate_after": round(len(kept) / len(names), 6) if names else None,
            "note": note,
            "removed_by_class": dict(collections.Counter(
                klass.get(n, "unlabelled") for n in lost)),
            "called_after_by_class": dict(collections.Counter(
                klass.get(n, "unlabelled") for n in kept)),
            "lost": lost}

    # ---- the shipped route, which this arm of the benchmark had never been run under ----
    if subject_cellular:
        for fb in (False, True):
            kept, census = witness_kept(base, subject_cellular, fallback=fb,
                                        overlap=overlap, margin=margin)
            key = f"witness_{'fallback' if fb else 'argmax'}"
            record(key, kept, "the subject witness of results/false_call_cut/, "
                              + ("as it ships (row-level fallback)" if fb else
                                 "as that report measured it (best row only)"))
            res["arms"][key]["census"] = census
    else:
        res["arms"]["witness_argmax"] = {
            "removed": None, "called_after": None, "rate_after": None,
            "note": "NOT APPLIED: no subject-side search was supplied. An empty table and a "
                    "search that never ran look identical, so this is a refusal, not a zero."}

    # ---- arm A: the plasmid competitor, two comparators ---------------------------------
    for which in ("plasmid_heldout", "plasmid_full"):
        if which not in rivals:
            continue
        merged = {n: rivals["cellular_name"].get(n, []) + rivals[which].get(n, [])
                  for n in names}
        kept = set(calls(names, viral, merged, overlap=overlap, margin=margin,
                         operating_bitscore=operating_bitscore))
        record(f"A_plasmid_competitor_{which}", kept,
               "the region contest with the plasmid protein index added to the rival set")
        # the control that can fail: the same rival set handed `control_margin` free bits
        kept_c = set(calls(names, viral, merged, overlap=overlap, margin=control_margin,
                           operating_bitscore=operating_bitscore))
        record(f"A_control_margin{int(control_margin)}_{which}", kept_c,
               f"the can-fail control: the same comparator at margin {control_margin} bits, "
               f"which must be able to cost a positive call")

    # ---- arm E: the subject-side plasmid witness, declared in the second round ----------
    if subject_plasmid:
        for fb in (False, True):
            kept, census = witness_kept(base, subject_plasmid, fallback=fb,
                                        overlap=overlap, margin=margin)
            key = f"E_subject_plasmid_witness_{'fallback' if fb else 'argmax'}"
            record(key, kept,
                   "arm E: the viral SUBJECT the call names is better explained as a "
                   "plasmid protein over the span the contig matched"
                   + (", row-level fallback as the shipped witness uses" if fb else
                      ", best row only"))
            res["arms"][key]["census"] = census
        kept_c, _ = witness_kept(base, subject_plasmid, fallback=True, overlap=overlap,
                                 margin=control_margin)
        record(f"E_control_margin{int(control_margin)}", kept_c,
               f"arm E's can-fail control at margin {control_margin} bits")

    # ---- arm F: the same gene in a viral record, declared in the third round ------------
    if subject_plasmid:
        f_decl = declaration()["the_third_round_declared_after_the_second"][
            "F_plasmid_gene_in_a_viral_record"]["production_point"]
        near = near_exact_only(subject_plasmid,
                               min_pident=float(f_decl["min_pident"]),
                               min_aln=int(f_decl["min_aln_aa"]))
        res["arms_note_F"] = {
            "subjects_with_any_plasmid_hit": len(subject_plasmid),
            "subjects_with_a_near_exact_plasmid_hit": len(near),
            "floor": f_decl}
        for fb in (False, True):
            kept, census = witness_kept(base, near, fallback=fb, overlap=overlap,
                                        margin=margin)
            key = f"F_plasmid_gene_in_a_viral_record_{'fallback' if fb else 'argmax'}"
            record(key, kept,
                   "arm F: the viral subject holds the SAME GENE as a plasmid record "
                   f">= {f_decl['min_pident']}% identity over >= {f_decl['min_aln_aa']} aa"
                   + (", row-level fallback as the shipped witness uses" if fb else
                      ", best row only"))
            res["arms"][key]["census"] = census

    # ---- arm A's declared margin grid: no production point, a price curve ---------------
    #
    # THE GRID IS A SECOND GATE ON THE BASELINE'S SURVIVORS, not the whole contest re-run at
    # a different margin, and the first implementation here got that wrong. `contest()`
    # applies one margin to EVERY rival, so passing a negative margin to the merged rival set
    # relaxed the CELLULAR side too and resurrected calls the shipped contest had already
    # removed: at margin -200 the dsDNAphage arm read 250 calls against a baseline of 245,
    # which is not a price curve for the plasmid side, it is a different rule. The declared
    # sentence is "the call stands unless the plasmid protein beats the viral one by more
    # than |margin| bits", so the plasmid gate is applied to the regions the baseline
    # contest already passed, at the plasmid margin, and the cellular side stays at the
    # production point. Recorded rather than quietly fixed.
    grid = declaration()["the_second_round_declared_after_the_first"]["A_margin_grid"]
    for m in grid["grid"]["margin_bits"]:
        if "plasmid_heldout" not in rivals:
            continue
        kept = set()
        for name, rows in base.items():
            pl = rivals["plasmid_heldout"].get(name, [])
            for v in rows:
                span = v["qe"] - v["qs"] + 1
                worse = [c for c in pl if rc._overlap(v, c) >= overlap * span]
                if not worse or v["bits"] > max(c["bits"] for c in worse) + float(m):
                    kept.add(name)
                    break
        record(f"A_grid_margin{int(m)}_plasmid_heldout", kept,
               f"arm A as a second gate at margin {m} bits - a DECLARED GRID POINT WITH NO "
               f"PRODUCTION POINT, measured to price the trade and not shippable from this "
               f"run")

    # ---- arm B: the taxonomy-filtered cellular comparator -------------------------------
    if "cellular_taxonomy" in rivals:
        kept = set(calls(names, viral, rivals["cellular_taxonomy"], overlap=overlap,
                         margin=margin, operating_bitscore=operating_bitscore))
        record("B_comparator_taxonomy", kept,
               "the same Swiss-Prot release with its viral entries removed by taxonomy "
               "lineage instead of by four description words")

    # ---- arm C: dominance at the declared f ---------------------------------------------
    f = float(declaration()["the_arms"]["C_dominance"]["production_point"]["f"])
    kept = set()
    share_census = collections.Counter()
    for name, rows in base.items():
        share = fcc.viral_best_share(
            [h for h in viral.get(name, []) if h["bits"] >= operating_bitscore],
            rivals["cellular_name"].get(name, []))
        share_census["not_measurable" if share is None else
                     f"under_{min(x for x in (0.25, 0.5, 0.75, 1.01) if share < x)}"] += 1
        if share is None or share >= f:
            kept.add(name)
    record(f"C_dominance_f{f}", kept,
           "viral share of the protein-explained span, at the f declared in "
           "experiments/false_call_cut.json arm D")
    res["arms"][f"C_dominance_f{f}"]["share_census"] = dict(share_census)

    # ---- arm D: the mobile-element name bound -------------------------------------------
    words = mobile_words()
    kept = {n for n, v in (res["strata_of_the_contest_survivors"].get("per_contig", {})
                           ).items() if not any(w in v["product"].lower() for w in words)}
    record("D_mobile_element_name", kept,
           "NOT SHIPPABLE, declared with no production point: a name test on the subject's "
           "description, here to bound the size of the class arm A is aimed at")
    res["arms"]["D_mobile_element_name"]["vocabulary"] = list(words)

    # ---- arm B's can-fail control: Swiss-Prot as shipped, 3.14% viral by entry ----------
    if "cellular_as_shipped" in rivals:
        kept = set(calls(names, viral, rivals["cellular_as_shipped"], overlap=overlap,
                         margin=margin, operating_bitscore=operating_bitscore))
        record("B_control_sprot_as_shipped", kept,
               "arm B's can-fail control: the comparator with its viral entries left in, "
               "which must be able to cost a positive call")

    # ---- the conjunctions, measured as conjunctions and never inferred from the parts ---
    for conj in (conjunctions or []):
        missing = [k for k in conj if k not in res["arms"]]
        if missing:
            raise SystemExit(
                f"--conjunction names {missing}, which this run did not measure "
                f"({sorted(res['arms'])}). A conjunction over an arm that did not run "
                f"would read as that arm removing nothing.")
        removed = {n for k in conj for n in res["arms"][k]["lost"]}
        record("+".join(conj), set(base) - removed,
               "the conjunction, measured as one rule rather than inferred from the parts")

    for which in ("plasmid_full", "plasmid_heldout"):
        if which in rivals:
            # BOTH indexes get a census. The holdout removes the negatives' own protein
            # SEQUENCES and nothing else, so near-exact relatives in other plasmid records
            # remain there by design - and how much near-exact signal survives the holdout
            # is the difference between these two rows, not something a reader should have
            # to assume.
            res[f"leak_census_{which}"] = leak_census(rivals[which], names)
    return res


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--sets", type=Path, required=True)
    ap.add_argument("--protein", type=Path, required=True,
                    help="public_bench_tools.py --out: its viral hits TSVs are reused")
    ap.add_argument("--index", default="r222", help="which index label's viral hits to read")
    ap.add_argument("--out", type=Path, required=True)
    ap.add_argument("--work", type=Path, required=True)
    ap.add_argument("--diamond", type=Path, required=True)
    ap.add_argument("--comparator", action="append", default=[], metavar="NAME=DMND_PREFIX",
                    help=f"repeatable; NAME is one of {COMPARATORS}")
    ap.add_argument("--subject-plasmid", type=Path, default=None,
                    help="blastp of the implicated viral subjects against the PLASMID "
                         "protein index: arm E of the second-round declaration")
    ap.add_argument("--conjunction", action="append", default=[],
                    help="comma-separated arm keys to measure as one rule; repeatable")
    ap.add_argument("--subject-cellular", type=Path, default=None,
                    help="blastp of the implicated viral subjects against the cellular "
                         "comparator (experiments/witness_subjects.py then DIAMOND blastp)")
    ap.add_argument("--viral-faa", type=Path, required=True,
                    help="the index's own FASTA, for subject descriptions")
    ap.add_argument("--labels", type=Path, default=None,
                    help="public_bench_labels.py --out, for the RNA/DNA split")
    ap.add_argument("--arm", action="append", default=[], required=True)
    ap.add_argument("--expect", action="append", default=[], metavar="ARM:ASKED/BEFORE/AFTER",
                    help="assert the published column before any arm is read; repeatable")
    ap.add_argument("--threads", type=int, default=4)
    ap.add_argument("--seed", type=int, default=1)
    ap.add_argument("--operating-bitscore", type=float, default=50.0)
    ap.add_argument("--control-margin", type=float, default=50.0)
    args = ap.parse_args()

    args.out.mkdir(parents=True, exist_ok=True)
    args.work.mkdir(parents=True, exist_ok=True)
    overlap, margin = rc.production_point()
    dbs = {}
    for spec in args.comparator:
        name, prefix = spec.split("=", 1)
        if name not in COMPARATORS:
            raise SystemExit(f"--comparator {name} is not one this script knows "
                             f"({COMPARATORS}); a comparator it cannot name is one whose "
                             f"content is not declared")
        dbs[name] = Path(prefix)
    if "cellular_name" not in dbs:
        raise SystemExit("--comparator cellular_name=... is required: it is the shipped "
                         "comparator and the baseline every arm is measured against")

    manifest = {"seed": args.seed, "index": args.index,
                # The declaration's own content hash, in every manifest, because an arm
                # table is only pre-declared if the file it was declared in can be pinned.
                "declaration": {"path": DECL.name, "sha256": provenance._sha(DECL)},
                "rule": rc.rule()["the_rule"],
                "production_point": {"overlap": overlap, "margin_bits": margin},
                "operating_bitscore": args.operating_bitscore,
                "control_margin_bits": args.control_margin,
                "comparators": {k: str(v) for k, v in dbs.items()},
                "arms": {}, "searches": {}}

    subject_cellular = (rc.read_hsps(args.subject_cellular, program="diamond_blastp")
                        if args.subject_cellular else {})
    subject_plasmid = (rc.read_hsps(args.subject_plasmid, program="diamond_blastp")
                       if args.subject_plasmid else {})
    manifest["subject_plasmid"] = {
        "path": str(args.subject_plasmid) if args.subject_plasmid else None,
        "subjects_with_a_plasmid_hit": len(subject_plasmid)}
    conjunctions = [c.split(",") for c in args.conjunction]
    manifest["conjunctions"] = conjunctions
    manifest["subject_cellular"] = {
        "path": str(args.subject_cellular) if args.subject_cellular else None,
        "subjects_with_a_cellular_hit": len(subject_cellular)}

    query_labels = {}
    if args.labels:
        path = args.labels / "query_labels.json"
        if not path.exists():
            raise SystemExit(f"{path} is missing: --labels names the output of "
                             f"public_bench_labels.py, and without it every positive arm "
                             f"would be reported pooled over nucleic-acid type")
        query_labels = json.loads(path.read_text())

    expect = {}
    for spec in args.expect:
        arm, nums = spec.split(":", 1)
        asked, before, after = (int(x) for x in nums.split("/"))
        expect[arm] = (asked, before, after)

    for arm in args.arm:
        fa = args.sets / "arms" / f"{arm}.fna"
        if not fa.exists():
            raise SystemExit(f"{fa} is missing")
        names = [l[1:].split()[0] for l in fa.open() if l.startswith(">")]
        viral_hits = args.protein / f"calls_protein_tier_{args.index}_{arm}.tsv"
        if not viral_hits.exists():
            raise SystemExit(
                f"{viral_hits} is missing: the protein tier has not been run over {arm} at "
                f"index {args.index}, and every arm would read as zero calls while looking "
                f"like a measurement")
        viral = rc.read_hsps(viral_hits)
        rivals = {}
        for name, db in dbs.items():
            tsv = args.out / f"rivals_{name}_{arm}.tsv"
            secs = search(args.diamond, db, fa, tsv, threads=args.threads)
            manifest["searches"][f"{name}/{arm}"] = secs
            rivals[name] = rc.read_hsps(tsv)
        res = arm_pass(arm, names, viral, rivals, subject_cellular, args.viral_faa,
                       nucleic_acid_class(arm, names, query_labels),
                       overlap=overlap, margin=margin,
                       operating_bitscore=args.operating_bitscore,
                       control_margin=args.control_margin,
                       subject_plasmid=subject_plasmid, conjunctions=conjunctions)
        if arm in expect:
            asked, before, after = expect[arm]
            got = (res["asked"], res["called_before_the_contest"],
                   res["contest_baseline_called"])
            if got != (asked, before, after):
                raise SystemExit(
                    f"{arm}: the published column does not reproduce. Expected "
                    f"asked/before/after {asked}/{before}/{after}, got {got[0]}/{got[1]}/"
                    f"{got[2]}. A staging difference that moves the fragment draw produces a "
                    f"plausible table about a different population, so this stops here.")
            res["reproduces_published"] = {"expected": list(expect[arm]), "got": list(got)}
        manifest["arms"][arm] = res
        print(json.dumps({arm: {k: v for k, v in res.items()
                                if k not in ("strata_of_the_contest_survivors",)}},
                         default=str)[:2000], flush=True)

    if args.labels:
        manifest["labels"] = str(args.labels)
    manifest["provenance"] = provenance.provenance(__file__)
    (args.out / f"plasmid_calls_s{args.seed}.json").write_text(
        json.dumps(manifest, indent=2, sort_keys=True) + "\n")
    print(f"wrote {args.out}/plasmid_calls_s{args.seed}.json")


if __name__ == "__main__":
    main()
