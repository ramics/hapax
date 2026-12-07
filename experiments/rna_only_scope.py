#!/usr/bin/env python3
"""Price an RNA-only scope for this cascade.

READ `experiments/rna_only_scope.json` FIRST; it is the pre-declaration and its sha256 is
in this script's manifest. Imo's claim is that shrinking the tool to just RNA viruses is
still hugely valuable. `results/plasmid_below_one/` is the reason that is worth pricing
rather than dismissing: every plasmid false call the cascade has trouble with is DNA-shaped
- relaxases, partition ATPases, transposases shared with the phages that mobilise them -
and a perfect per-gene plasmid annotation reaches 7.14%, not 1% (SPEC 11.35). An RNA-only
scope does not solve that problem. It declines to be in it, which is a different and
legitimate move, and it has a price in three currencies: the DNA viruses given up, the RNA
recall the scope rule itself costs, and the divergent RNA it costs at distance.

WHAT THE RULE IS. One condition, declared in two framings that are the same condition:
"keep a call only if a surviving row's subject is an RNA virus" and the brief's "refuse
DNA-virus-only hits" are negations of each other over the same rows. They are computed once
and reported once, with that fact, because `results/mobile_gene_gate/` shipped a control
(C7) declared independent that turned out to be its own test mirrored, and the lesson there
was to find the tautology before the run rather than in the report.

WHY THE BOUNDARY IS Orthornavirae AND NOT Riboviria. Riboviria holds two kingdoms:
Orthornavirae, the RNA viruses that encode an RdRp, and Pararnavirae, the reverse-
transcribing viruses, some of which (the hepadnaviruses) have DNA genomes. A scope
described as "just RNA viruses" is Orthornavirae. Riboviria is computed as a declared
variant so the choice is a reported number rather than a buried one.

WHY THE LABEL TABLE IS NOT A NAME TEST. The r222 release catalogue carries a taxid against
every subject accession, so the label is a lineage walk and not a string match on an
organism name. That matters because `results/plasmid_ambiguity/` lost a day to a substring
test that selected `Choline_kinase` for `holin`. The one place a name is still used is arm
R, the RdRp-evidence arm, and there the word list is in the declaration with its basis and
is matched on word boundaries.

WHAT THE DECIDING CONTROL IS. C2: under the scope rule the 400 real dsDNA phage fragments
must collapse. If restricting to RNA costs nothing on dsDNA phage, the label table or the
rule is broken and no other number here is readable. A gate that refuses nothing and a gate
that was never applied look identical in a results table, which is the defect the witness's
own wiring shipped with.

WHAT THIS DOES NOT DO. It does not touch `src/`. An RNA-only scope is a decision about what
the tool is for, and that decision is Imo's.
"""
from __future__ import annotations

import argparse
import collections
import gzip
import json
import math
import random
import re
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))

import distant_range as dr               # noqa: E402  the tiers, imported never re-typed
import plasmid_below_one as pbo          # noqa: E402  the reference curve and its ROC code
import plasmid_calls as pc               # noqa: E402
import provenance                        # noqa: E402
import region_contest as rc              # noqa: E402

DECL = Path(__file__).resolve().parent / "rna_only_scope.json"

#: NCBI taxonomy nodes. Orthornavirae is the RNA-virus kingdom; Riboviria is the realm
#: above it and also holds the reverse-transcribing viruses, which is why the scope is the
#: kingdom and not the realm. Both are declared.
ORTHORNAVIRAE = 2732396
RIBOVIRIA = 2559587

NEGATIVE = pbo.NEGATIVE                       # neg_plasmid_b1500
POSITIVE_DSDNA = pbo.POSITIVE_DSDNA           # nonrefseq_dsDNAphage_b1500
POSITIVE_RNA_WHOLE = pbo.POSITIVE_RNA         # nonrefseq_RNA, full length
POSITIVE_RNA_FRAG = "nonrefseq_RNA_b1500"     # new here: the matched unit
POSITIVE_WHOLE = pbo.POSITIVE_WHOLE

#: AMENDMENT 1, added after arm R ran and BEFORE its numbers were written into any prose.
#: The declared RdRp word list says `rna-dependent rna polymerase`. RefSeq's own product
#: string for this protein is `RNA-directed RNA polymerase`, and the declared list does not
#: hold it, so arm R read 0 of 365 on an arm where 221 of the 365 winning subjects ARE the
#: polymerase. The declaration is NOT edited - every manifest pins it by sha256, and editing
#: a pre-registration breaks the link to the runs that cite it, which is the convention
#: `results/mobile_gene_gate/` set when it left a stale section number in place on purpose.
#: So the corrected list lives here, is labelled post hoc wherever it is reported, and the
#: declared arm's zero is reported beside it as the measurement it actually is: a hand-written
#: vocabulary missing the one string that mattered, found by the product census and not by
#: reading the code.
RDRP_AMENDED = ("rna-directed rna polymerase", "rna directed rna polymerase")

#: The minimum share of the subject table that must resolve to a lineage before any arm is
#: read. A mostly-unresolved table refuses nearly every call and reads as perfect
#: specificity, which is the shape of defect `results/plasmid_below_one/` caught in its
#: oracle arm by censusing the lookup instead of trusting it.
MIN_RESOLVED = 0.99


class Disagrees(pbo.Disagrees):
    """Raised instead of continuing from an instrument that did not check out."""


# --------------------------------------------------------------------------------------
# the label table
# --------------------------------------------------------------------------------------

def read_catalog(path: Path) -> dict[str, int]:
    """accession -> taxid, from a RefSeq release catalogue as `public_bench_sets.py` wrote it.

    Four columns: accession, taxid, organism, length. The taxid is why this is not a name
    lookup: the organism string in a RefSeq defline can carry nested brackets
    (`Sida golden mosaic Buckup virus-[Jamaica:St. Elizabeth:2004]`) and two organisms in
    this release do not appear as scientific names in the taxdump at all, so a
    name-matching route would have silently mislabelled them.
    """
    out: dict[str, int] = {}
    with open(path) as fh:
        for line in fh:
            p = line.rstrip("\n").split("\t")
            if len(p) >= 2 and p[1].isdigit():
                out[p[0]] = int(p[1])
    if not out:
        raise Disagrees(f"{path} gave no accession->taxid rows. An empty catalogue labels "
                        f"every subject unresolved, which the scope rule reads as 'not RNA' "
                        f"and which would refuse every call while looking like specificity.")
    return out


def read_taxonomy(nodes: Path) -> dict[int, int]:
    """taxid -> parent taxid."""
    parent: dict[int, int] = {}
    with open(nodes) as fh:
        for line in fh:
            p = [x.strip() for x in line.split("|")]
            parent[int(p[0])] = int(p[1])
    if len(parent) < 100_000:
        raise Disagrees(f"{nodes} holds {len(parent)} nodes, which is not a taxdump.")
    return parent


def lineage(taxid: int, parent: dict[int, int]) -> list[int]:
    """The taxid's ancestors, root last. Cycle-safe: a malformed dump must not hang."""
    out, seen = [], set()
    t = taxid
    while t and t not in seen:
        seen.add(t)
        out.append(t)
        if t == 1:
            break
        t = parent.get(t, 0)
    return out


def label_subjects(subjects: set[str], catalog: dict[str, int],
                   parent: dict[int, int]) -> tuple[dict[str, str], dict]:
    """Label every named subject rna / reverse_transcribing / dna / unresolved.

    `unresolved` is a class and not a default: the scope rule treats it as NOT RNA
    evidence, which refuses the call, and the census below is what makes that readable.
    The same convention as `library_facts`: the fallback is the bug, so the one thing that
    cannot happen is an unresolved subject being quietly counted as RNA.
    """
    lab: dict[str, str] = {}
    for s in sorted(subjects):
        t = catalog.get(s)
        if not t:
            lab[s] = "unresolved"
            continue
        L = lineage(t, parent)
        if ORTHORNAVIRAE in L:
            lab[s] = "rna"
        elif RIBOVIRIA in L:
            lab[s] = "reverse_transcribing"
        elif len(L) <= 1:
            lab[s] = "unresolved"
        else:
            lab[s] = "dna"
    census = dict(collections.Counter(lab.values()))
    resolved = sum(v for k, v in census.items() if k != "unresolved")
    share = resolved / len(lab) if lab else 0.0
    if share < MIN_RESOLVED:
        raise Disagrees(
            f"only {resolved} of {len(lab)} subjects ({share:.4f}) resolved to a lineage, "
            f"below the declared floor of {MIN_RESOLVED}. A mostly-unresolved table makes "
            f"the scope rule refuse nearly everything and read as perfect specificity.")
    return lab, {"subjects": len(lab), "by_class": census,
                 "resolved_share": round(share, 6), "floor": MIN_RESOLVED}


# --------------------------------------------------------------------------------------
# the production stage's entry point into this module
# --------------------------------------------------------------------------------------

#: What a `--rna-scope-dir` must hold. One catalogue file and one taxonomy dump, named so
#: that the stage refuses a directory that is missing either rather than labelling every
#: subject unresolved - which the scope rule reads as "not RNA" and which would empty the
#: scoped output while looking like specificity.
SCOPE_DIR_FILES = ("catalog.tsv", "nodes.dmp")


def labels_for_dir(d: Path, subjects: set[str]) -> tuple[dict[str, str], dict]:
    """Label the subjects a run's calls name, from a staged scope directory.

    THE PRODUCTION STAGE CALLS THIS RATHER THAN CARRYING ITS OWN LOOKUP, for the reason
    `experiments/SHARED.md` records twice over: the label table IS the scope rule's
    operating point, and a second lineage walk would be a second instrument answering
    under one name. `results/rna_only_scope/` and `results/rna_all/` were measured with
    these three functions, so a scoped output produced by anything else is not the thing
    those reports priced.

    REFUSES A MISSING FILE INSTEAD OF FALLING BACK. Same rule as `library_facts`: an
    absent catalogue resolves nothing, the scope keeps nothing, and the run reports a
    clean empty RNA output. The one failure this module exists to make impossible.
    """
    missing = [f for f in SCOPE_DIR_FILES if not (d / f).exists()]
    if missing:
        raise Disagrees(
            f"{d} is missing {', '.join(missing)}. The scope rule needs an "
            f"accession->taxid catalogue for the release the protein index was built "
            f"from and the NCBI taxonomy dump; without either, every subject labels "
            f"'unresolved', the rule keeps nothing, and the scoped output is empty for a "
            f"reason no reader could see. `experiments/rna_only_scope_run.sh` holds the "
            f"two commands that build this directory.")
    catalog = read_catalog(d / "catalog.tsv")
    parent = read_taxonomy(d / "nodes.dmp")
    return label_subjects(subjects, catalog, parent)


def scoped_call_set(rows: list[dict], d: Path, variant: str) -> tuple[list[dict], dict]:
    """The RNA-scoped subset of a run's calls, and the census that makes it readable.

    THE INPUT LIST IS NOT TOUCHED and the subset keeps its order, because the additive
    output's one guarantee is that the primary call set is what it would have been. A
    filter written in place here would be the same defect as the gate's
    copy-of-the-winning-row: correct-looking, and silently a different output.

    The class of every call is counted, not only the kept ones: an empty scoped file and a
    scope that resolved nothing look identical otherwise, and this repo has had to learn
    that twice (`experiments/SHARED.md`).
    """
    lab, label_census = labels_for_dir(d, {r["subject"] for r in rows if r.get("subject")})
    want = scope_classes(variant)
    kept = [r for r in rows if lab.get(r.get("subject"), "unresolved") in want]
    census = {
        "variant": variant,
        "rule": "the call's WINNING subject is in kingdom by NCBI lineage (arm N-strict "
                "of results/rna_only_scope/)",
        "calls": len(kept),
        "calls_asked": len(rows),
        "contigs": len({r["contig"] for r in kept}),
        "share_of_calls": (len(kept) / len(rows)) if rows else None,
        "by_class": dict(collections.Counter(
            lab.get(r.get("subject"), "unresolved") for r in rows)),
        "label_table": label_census,
        "what_it_does_not_say": (
            "nothing here adjudicates a call. The scope says the nearest relative is an "
            "RNA virus, not that the contig is one, and SPEC 11.18/11.19 forbid reading "
            "either as a novelty claim or as a statement about a host"),
    }
    return kept, census


# --------------------------------------------------------------------------------------
# the scope rule, in its three declared forms, and the RdRp arm
# --------------------------------------------------------------------------------------

def _rna_classes(variant: str) -> set[str]:
    if variant == "orthornavirae":
        return {"rna"}
    if variant == "riboviria":
        return {"rna", "reverse_transcribing"}
    raise Disagrees(f"unknown scope variant {variant!r}")


def scope_classes(variant: str) -> set[str]:
    """The label classes a scope variant keeps. Public because the production stage needs
    exactly this set and nothing else out of the rule, and a caller that re-typed
    `{"rna"}` would be a second definition of the kingdom boundary."""
    return _rna_classes(variant)


def scope_keeps(name: str, surviving: list[dict], winning: dict | None,
                lab: dict[str, str], *, variant: str, strict: bool) -> bool:
    """Does the scope rule keep this call?

    `strict=False` is arm N: any surviving row's subject is an RNA virus. `strict=True` is
    arm N-strict: the WINNING row - the row the witness fallback left the call standing on -
    is an RNA virus. The two are different rules and not two spellings of one: N is
    satisfied by a row the call does not rest on.
    """
    want = _rna_classes(variant)
    if strict:
        return bool(winning) and lab.get(winning["subject"], "unresolved") in want
    return any(lab.get(r["subject"], "unresolved") in want for r in surviving)


def rdrp_matcher(phrases: list[str]):
    """A word-boundary matcher over a subject's product string.

    Word boundaries and not substrings, because a plain substring test has already cost
    this project two withdrawn selections: `choline` contains `holin` and `tetraspanin`
    contains `spanin` (`results/plasmid_ambiguity/`).
    """
    pats = [re.compile(r"(?<![a-z0-9])" + re.escape(p) + r"(?![a-z0-9])") for p in phrases]

    def hit(product: str) -> bool:
        low = (product or "").lower()
        return any(p.search(low) for p in pats)
    return hit


def rdrp_keeps(surviving: list[dict], defl: dict[str, str], hit) -> bool:
    return any(hit(defl.get(r["subject"], "")) for r in surviving)


# --------------------------------------------------------------------------------------
# main
# --------------------------------------------------------------------------------------

def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--sets", type=Path, required=True)
    ap.add_argument("--protein", type=Path, required=True)
    ap.add_argument("--rivals", type=Path, required=True)
    ap.add_argument("--subject-cellular", type=Path, required=True)
    ap.add_argument("--viral-faa", type=Path, required=True)
    ap.add_argument("--catalog", type=Path, action="append", required=True,
                    help="a release catalogue: accession, taxid, organism, length. Repeat "
                         "it: the near arms are searched against r222 and the distance "
                         "arms against r238, and a subject the catalogue does not hold is "
                         "labelled unresolved, which the scope rule reads as not-RNA. "
                         "Every catalogue's hash is in the manifest.")
    ap.add_argument("--nodes-dmp", type=Path, required=True)
    ap.add_argument("--gate", type=Path, required=True,
                    help="results/mobile_gene_gate/mobile_gene_gate_plasmid_s1.json, an INPUT")
    ap.add_argument("--gate-point", default="S_mobile_strict_Hsubject")
    ap.add_argument("--tiers", type=Path, required=True,
                    help="results/plasmid_ambiguity/tiers.tsv, an INPUT")
    ap.add_argument("--genomad-committed", type=Path, required=True,
                    help="results/public_bench/tools_cmp_s1.json, an INPUT: geNomad's own "
                         "arm results, so its side of the comparison needs no new run")
    ap.add_argument("--panel-dir", type=Path, default=None,
                    help="mobile_gate_distant.py panel --out: the committed panel, laid out")
    ap.add_argument("--panel-cds-hits", type=Path, default=None,
                    help="blastp of the panel's CDS translations: half the tier removal")
    ap.add_argument("--tier-arm", action="append", default=[], metavar="ARM=VIRAL,CELL",
                    help="a distance arm: its blastx tables against the viral index and "
                         "the name-filtered cellular comparator")
    ap.add_argument("--tier-subject-cellular", type=Path, default=None,
                    help="the witness's own blastp for the DISTANCE arms. They are searched "
                         "against a different index from the near arms, so they implicate "
                         "different subjects; passing the near arms' table here would apply "
                         "the witness to a subject set it does not cover, and the witness "
                         "keeping a call it never saw is indistinguishable from the witness "
                         "being applied. Required whenever --tier-arm is given.")
    ap.add_argument("--expect-tier", action="append", default=[],
                    metavar="ARM:none/self/id50/id35/id25",
                    help="the committed shipped-route genome counts per tier, from "
                         "results/mobile_gate_distant/gate.json. Asserted, because the "
                         "whole distance side of this run rests on the panel having been "
                         "re-staged correctly, and a tier that is shallower than the "
                         "published one reads as retention rather than as a staging bug.")
    ap.add_argument("--production-evidence", type=Path, default=None,
                    help="a shipped run's removal_evidence.tsv, an INPUT: C7's scope census")
    ap.add_argument("--production-shipped-calls", type=Path, default=None,
                    help="results/tool_adjudication/hapax_shipped_calls.txt, an INPUT")
    ap.add_argument("--index", default="r222")
    ap.add_argument("--arm", action="append", default=[], required=True)
    ap.add_argument("--expect", action="append", default=[],
                    metavar="ARM:BEFORE/CONTEST/SHIPPED/GATED")
    ap.add_argument("--bootstrap", type=int, default=2000)
    ap.add_argument("--draws", type=int, default=2000)
    ap.add_argument("--out", type=Path, required=True)
    ap.add_argument("--seed", type=int, default=1)
    args = ap.parse_args()

    args.out.mkdir(parents=True, exist_ok=True)
    rng = random.Random(args.seed)
    overlap, margin = rc.production_point()
    decl = json.loads(DECL.read_text())
    gate = pbo.committed_gate(args.gate, args.gate_point)
    tiers = pbo.clean_tier(args.tiers)
    subject_cellular = rc.read_hsps(args.subject_cellular, program="diamond_blastp")
    if not subject_cellular:
        raise Disagrees(f"{args.subject_cellular} gave no subject-side rows; an empty "
                        f"witness table keeps every call and reads as 'removed nothing'.")

    man = {
        "seed": args.seed,
        "declaration": {"path": DECL.name, "sha256": provenance._sha(DECL)},
        "index": args.index,
        "production_point": {"overlap": overlap, "margin_bits": margin},
        "operating_bitscore": pbo.OPERATING_BITSCORE,
        "scope_boundary": {
            "class": "Orthornavirae", "taxid": ORTHORNAVIRAE,
            "variant_also_reported": {"class": "Riboviria", "taxid": RIBOVIRIA},
            "why": decl["the_label_table"]["the_boundary_and_why_it_is_not_Riboviria"],
        },
        "inputs_that_are_committed_results": {
            "mobile_gene_gate": {k: v for k, v in gate.items() if k != "by_arm"},
            "plasmid_ambiguity_tiers": {k: v for k, v in tiers.items() if k != "clean"},
            "public_bench_tools_cmp": {"path": str(args.genomad_committed),
                                       "sha256": provenance._sha(args.genomad_committed)},
            "release_catalogues": [{"path": str(c), "sha256": provenance._sha(c)}
                                   for c in args.catalog],
        },
        "arms": {},
    }

    expect = {}
    for spec in args.expect:
        arm, nums = spec.split(":", 1)
        expect[arm] = tuple(int(x) for x in nums.split("/"))

    # ---- the cascade, reproduced before anything new is read -------------------------
    cascade: dict[str, dict] = {}
    for arm in args.arm:
        names = pbo.read_arm(args.sets, arm)
        vt = args.protein / f"calls_protein_tier_{args.index}_{arm}.tsv"
        rt = args.rivals / f"rivals_cellular_name_{arm}.tsv"
        for p in (vt, rt):
            if not p.exists():
                raise SystemExit(f"{p} is missing; the arm would read as zero calls while "
                                 f"looking like a measurement")
        viral = rc.read_hsps(vt)
        cellular = rc.read_hsps(rt)
        w = pbo.winning_rows(names, viral, cellular, subject_cellular, overlap=overlap,
                             margin=margin, operating_bitscore=pbo.OPERATING_BITSCORE)
        before = sum(1 for n in names if viral.get(n)
                     and max(v["bits"] for v in viral[n]) >= pbo.OPERATING_BITSCORE)
        removed = gate["by_arm"].get(arm, {}).get("removed", set())
        gated = {n: r for n, r in w["rows"].items() if n not in removed}
        col = (before, len(w["base"]), len(w["rows"]), len(gated))
        if arm in expect and col != expect[arm]:
            raise Disagrees(
                f"{arm}: this run reads before/contest/shipped/gated = {col}, the "
                f"declaration's published column is {expect[arm]}. Nothing is computed "
                f"from a cascade that does not reproduce.")
        near = sum(1 for n in names if any(h["pident"] >= 95.0 and h["aln"] >= 50
                                           for h in viral.get(n, [])))
        cascade[arm] = {"names": names, "viral": viral, "rows": gated,
                        "base": w["base"], "column": col,
                        "near_exact": {n for n in names
                                       if any(h["pident"] >= 95.0 and h["aln"] >= 50
                                              for h in viral.get(n, []))}}
        man["arms"][arm] = {
            "asked": len(names), "protein_tier": before,
            "contest_survivors": len(w["base"]), "after_the_witness": len(w["rows"]),
            "after_the_gate": len(gated),
            "rate_after_the_gate": round(len(gated) / len(names), 6) if names else None,
            "near_exact_leak_census": {
                "queries_with_a_>=95%_identity_hit_over_>=50_aa": near,
                "share": round(near / len(names), 6) if names else None},
            "witness_census": w["census"],
        }

    # ---- C4: the label table and its census ------------------------------------------
    catalog: dict[str, int] = {}
    for c in args.catalog:
        for k, v in read_catalog(c).items():
            catalog.setdefault(k, v)
    parent = read_taxonomy(args.nodes_dmp)
    all_subjects = {r["subject"] for a in cascade.values() for rows in (a["base"].values(),)
                    for surv in rows for r in surv}
    lab, label_census = label_subjects(all_subjects, catalog, parent)
    man["C4_label_table"] = label_census
    man["C4_label_table"]["nodes_dmp_sha256"] = provenance._sha(args.nodes_dmp)
    man["C4_label_table"]["per_arm_class_of_the_called_subject"] = {
        arm: dict(collections.Counter(lab.get(r["subject"], "unresolved")
                                      for r in cascade[arm]["rows"].values()))
        for arm in args.arm}

    json.dump(man, (args.out / ".started").open("w"))

    # ---- the scope rule, every declared form, every arm ------------------------------
    defl = pc.deflines(args.viral_faa, all_subjects)
    wide = rdrp_matcher(decl["rdrp_word_list"]["phrases"])
    narrow = rdrp_matcher(decl["rdrp_word_list"]["phrases"][:3])

    RULES = {
        "N_scope_any_surviving_row": dict(variant="orthornavirae", strict=False),
        "N_strict_the_winning_row": dict(variant="orthornavirae", strict=True),
        "N_riboviria_any_surviving_row": dict(variant="riboviria", strict=False),
    }
    kept: dict[str, dict[str, set[str]]] = {}
    for rule, kw in RULES.items():
        kept[rule] = {}
        for arm in args.arm:
            c = cascade[arm]
            kept[rule][arm] = {n for n, r in c["rows"].items()
                               if scope_keeps(n, c["base"].get(n, []), r, lab, **kw)}
    amended = rdrp_matcher(list(decl["rdrp_word_list"]["phrases"][:3]) + list(RDRP_AMENDED))
    for rule, hit in (("R_rdrp_wide", wide), ("R_rdrp_narrow", narrow),
                      ("R_rdrp_narrow_amended_POST_HOC", amended)):
        kept[rule] = {}
        for arm in args.arm:
            c = cascade[arm]
            kept[rule][arm] = {n for n, r in c["rows"].items()
                               if rdrp_keeps(c["base"].get(n, []), defl, hit)}

    def rate(arm: str, names_kept: set[str]) -> dict:
        n = len(cascade[arm]["names"])
        ne = cascade[arm]["near_exact"]
        notleak = [x for x in cascade[arm]["names"] if x not in ne]
        return {
            "called": len(names_kept),
            "asked": n,
            "rate": round(len(names_kept) / n, 6) if n else None,
            "clean_tier_rate": (
                round(len(names_kept & tiers["clean"]) / len(tiers["clean"]), 6)
                if arm == NEGATIVE else None),
            "non_leaky_subset": {
                "asked": len(notleak),
                "called": len(names_kept & set(notleak)),
                "rate": round(len(names_kept & set(notleak)) / len(notleak), 6)
                if notleak else None},
        }

    man["amendment_1_the_declared_rdrp_word_list_is_wrong"] = {
        "declared": decl["rdrp_word_list"]["phrases"][:3],
        "what_refseq_actually_writes": "RNA-directed RNA polymerase",
        "added_post_hoc": list(RDRP_AMENDED),
        "why_the_declaration_is_not_edited":
            "every manifest pins experiments/rna_only_scope.json by sha256, so editing it "
            "would break the link between the pre-registration and the runs that cite it. "
            "The declared arm's number stands as measured and the corrected arm is labelled "
            "POST_HOC wherever it appears.",
        "what_it_measures": "how fragile a hand-written vocabulary is next to a taxonomy "
            "lookup. One word - dependent against directed - took the declared arm from "
            "most of the RNA arm to none of it, on a subject set where the winning product "
            "string is the polymerase in 221 of 365 cases.",
    }
    man["the_scope_rule"] = {
        "the_two_framings_are_one_condition": decl["arms"]["D_refuse_dna_only"],
        "by_rule": {rule: {arm: rate(arm, kept[rule][arm]) for arm in args.arm}
                    for rule in kept},
        "the_shipped_cascade_for_comparison": {
            arm: rate(arm, set(cascade[arm]["rows"])) for arm in args.arm},
    }

    # ---- C2: the deciding control ----------------------------------------------------
    base_dsdna = len(cascade[POSITIVE_DSDNA]["rows"])
    after_dsdna = len(kept["N_scope_any_surviving_row"][POSITIVE_DSDNA])
    man["C2_the_dna_arm_must_lose"] = {
        "what_it_asserts": decl["controls"]["C2_the_dna_arm_must_lose"],
        "dsDNA_phage_calls_before": base_dsdna,
        "dsDNA_phage_calls_after_the_scope_rule": after_dsdna,
        "share_lost": round(1 - after_dsdna / base_dsdna, 6) if base_dsdna else None,
        "fires": after_dsdna < 0.05 * base_dsdna,
    }
    if not man["C2_the_dna_arm_must_lose"]["fires"]:
        man["C2_the_dna_arm_must_lose"]["VERDICT"] = (
            "K4: the scope rule left most of the dsDNA phage arm standing. Either the "
            "label table or the rule is wrong, and no other number in this manifest is "
            "readable. Reported rather than hidden.")

    # ---- the AUROC the brief asks for: RNA positives against plasmid negatives -------
    neg = {n: pbo.scores(r) for n, r in cascade[NEGATIVE]["rows"].items()}
    nneg = len(cascade[NEGATIVE]["names"])
    man["AUROC_rna_against_plasmid"] = {}
    for parm in (POSITIVE_RNA_FRAG, POSITIVE_RNA_WHOLE):
        if parm not in cascade:
            continue
        pos = {n: pbo.scores(r) for n, r in cascade[parm]["rows"].items()}
        npos = len(cascade[parm]["names"])
        block = {}
        for key in pbo.SCORE_KEYS:
            ci = pbo.auroc_ci([v[key] for v in pos.values()], npos,
                              [v[key] for v in neg.values()], nneg,
                              draws=args.bootstrap, rng=rng)
            block[key] = {
                "auroc": round(pbo.auroc([v[key] for v in pos.values()], npos,
                                         [v[key] for v in neg.values()], nneg), 6),
                "bootstrap": ci,
                "at_below_1pct": pbo.operating_point(pos, npos, neg, nneg, key,
                                                     below=0.01),
                "at_below_0.6pct": pbo.operating_point(pos, npos, neg, nneg, key,
                                                       below=0.006),
            }
        # and the same curve with the scope rule applied first: a gated-away call is an
        # absence, padded at -inf, exactly as an uncalled query is.
        gpos = {n: v for n, v in pos.items()
                if n in kept["N_scope_any_surviving_row"][parm]}
        gneg = {n: v for n, v in neg.items()
                if n in kept["N_scope_any_surviving_row"][NEGATIVE]}
        for key in pbo.SCORE_KEYS:
            block[key]["auroc_with_the_scope_rule_applied"] = round(
                pbo.auroc([v[key] for v in gpos.values()], npos,
                          [v[key] for v in gneg.values()], nneg), 6)
        man["AUROC_rna_against_plasmid"][parm] = block

    # ---- G: geNomad at a matched point, from its committed results -------------------
    gm = json.loads(args.genomad_committed.read_text())["results"]
    gmrows = {}
    for arm in (NEGATIVE, POSITIVE_RNA_FRAG, POSITIVE_RNA_WHOLE, POSITIVE_DSDNA):
        k = f"genomad/{arm}"
        if k in gm:
            r = gm[k]
            gmrows[arm] = {"asked": r["asked"], "called": r["called"],
                           "rate": round(r["called"] / r["asked"], 6),
                           "marker_set": r.get("marker_set")}
    man["G_genomad_committed"] = {
        "rows": gmrows,
        "note": "geNomad's own committed arm results from results/public_bench/. Its RNA "
                "side needed no new run; what was missing was hapax's, because the "
                "committed hapax RNA numbers are FULL LENGTH and this run adds the "
                "1,500 nt arm the plasmid negatives are measured on.",
    }

    # ---- C5: the fixed-total random null ---------------------------------------------
    # Imported shape, not a local reimplementation: pool the plasmid and RNA calls, remove
    # the same TOTAL at random, and count how many land on the RNA arm. Says whether the
    # scope rule spares RNA better than a cut of its own size.
    for parm in (POSITIVE_RNA_FRAG, POSITIVE_RNA_WHOLE):
        if parm not in cascade:
            continue
        pool = ([(NEGATIVE, n) for n in cascade[NEGATIVE]["rows"]]
                + [(parm, n) for n in cascade[parm]["rows"]])
        total_removed = ((len(cascade[NEGATIVE]["rows"])
                          - len(kept["N_scope_any_surviving_row"][NEGATIVE]))
                         + (len(cascade[parm]["rows"])
                            - len(kept["N_scope_any_surviving_row"][parm])))
        measured = (len(cascade[parm]["rows"])
                    - len(kept["N_scope_any_surviving_row"][parm]))
        at_or_below = 0
        for _ in range(args.draws):
            drawn = rng.sample(pool, min(total_removed, len(pool)))
            if sum(1 for a, _n in drawn if a == parm) <= measured:
                at_or_below += 1
        man.setdefault("C5_fixed_total_random_null", {})[parm] = {
            "pool": len(pool), "removed_total": total_removed,
            "measured_cost_on_the_positive_arm": measured,
            "draws": args.draws, "draws_at_or_below_the_measured_cost": at_or_below,
            "reads_as_a_random_cut": at_or_below > 0.05 * args.draws,
        }

    # ---- the census that makes arm R readable ----------------------------------------
    # A word test that reads zero and a word test that never ran look identical in a
    # table, which is why `results/plasmid_below_one/` was made to record an explicit
    # census of "no significant hits". Arm R reads 0 of 365 on the RNA arm with the narrow
    # word list; this says what those 365 subjects are actually CALLED, so the zero is a
    # statement about RefSeq's product strings rather than an unrun search.
    man["R_product_census"] = {}
    for arm in (POSITIVE_RNA_FRAG, POSITIVE_RNA_WHOLE, NEGATIVE):
        if arm not in cascade:
            continue
        words: collections.Counter = collections.Counter()
        for r in cascade[arm]["rows"].values():
            d = defl.get(r["subject"], "")
            d = d.split(" ", 1)[1] if " " in d else d
            d = re.sub(r"\s*\[[^\]]*\]\s*$", "", d).strip().lower()
            words[d] += 1
        man["R_product_census"][arm] = {
            "distinct_products": len(words),
            "commonest": words.most_common(12),
            "share_naming_a_polymerase_narrowly": round(
                sum(n for w, n in words.items() if narrow(w)) / max(sum(words.values()), 1), 6),
            "share_naming_one_with_the_amended_list": round(
                sum(n for w, n in words.items() if amended(w)) / max(sum(words.values()), 1), 6),
            "share_naming_one_widely": round(
                sum(n for w, n in words.items() if wide(w)) / max(sum(words.values()), 1), 6),
        }

    # ---- C7: the scope census on a real sample ---------------------------------------
    # An RNA-only scope is a claim about what the tool refuses to answer, and the libraries
    # this project runs on are mostly DNA. This reads the SHIPPED production run's own
    # committed evidence file and labels each viral call's winning subject, so the share of
    # a real sample's calls that falls inside the scope is a number rather than an
    # intuition. Both populations are reported: the 5,804 contigs with a viral protein row
    # and the 742 the false-call gates actually kept.
    if args.production_evidence and args.production_shipped_calls:
        shipped = {x.strip() for x in args.production_shipped_calls.read_text().split()
                   if x.strip()}
        rows: dict[str, str] = {}
        with open(args.production_evidence) as fh:
            head = fh.readline().rstrip("\n").split("\t")
            ci = {k: i for i, k in enumerate(head)}
            for line in fh:
                f = line.rstrip("\n").split("\t")
                if len(f) <= ci["subject_or_taxon"]:
                    continue
                if f[ci["route"]] == "protein" and f[ci["index"]] == "viral":
                    rows[f[ci["contig"]]] = f[ci["subject_or_taxon"]]
        if not rows:
            raise Disagrees(f"{args.production_evidence} gave no viral protein rows; an "
                            f"empty table reads as 'no call is in scope', which is the "
                            f"answer this census exists to earn rather than assume.")
        prod_lab, prod_census = label_subjects(set(rows.values()), catalog, parent)
        def share(names: set[str]) -> dict:
            c = collections.Counter(prod_lab.get(rows[n], "unresolved")
                                    for n in names if n in rows)
            tot = sum(c.values())
            return {"n": tot, "by_class": dict(c),
                    "in_scope_orthornavirae": round(c["rna"] / tot, 6) if tot else None,
                    "in_scope_riboviria": round((c["rna"] + c["reverse_transcribing"]) / tot,
                                                6) if tot else None}
        man["C7_scope_census_on_the_production_sample"] = {
            "evidence": {"path": str(args.production_evidence),
                         "sha256": provenance._sha(args.production_evidence)},
            "shipped_calls": {"path": str(args.production_shipped_calls),
                              "sha256": provenance._sha(args.production_shipped_calls),
                              "n": len(shipped)},
            "label_table": prod_census,
            "every_contig_with_a_viral_protein_row": share(set(rows)),
            "the_calls_the_gates_kept": share(shipped),
            "what_it_does_not_say": "This is the share of the run's VIRAL CALLS that is in "
                "scope, not the share of the sample. It says nothing about how much RNA "
                "virus is present and unidentified, and nothing about what an RNA-only "
                "tool would false-call on this library's cellular background - that "
                "negative is this sample's own named background, which is not re-stageable "
                "in a container (data/ is gitignored, SRA unreachable).",
        }

    # ---- the distance arms ------------------------------------------------------------
    # The tiers are a hit FILTER over one search, composed so each is a superset of the one
    # above; the removal is the UNION of what the CDS blastp route and the genome blastx
    # route reach, because results/distant_range/ measured that taking one route's removal
    # leaks - at its deepest tier 45% of genomes were still called by relatives the other
    # route had never aligned. tier_filters and filtered_hsps are imported, never re-typed.
    if args.tier_arm and not (args.panel_cds_hits and args.panel_dir
                              and args.tier_subject_cellular):
        raise SystemExit("--tier-arm needs --panel-dir, --panel-cds-hits and "
                         "--tier-subject-cellular; a tier arm missing any of them is a "
                         "shallower tier or an unapplied witness wearing the same label")
    if args.tier_arm:
        tier_subject_cellular = rc.read_hsps(args.tier_subject_cellular,
                                             program="diamond_blastp")
        if not tier_subject_cellular:
            raise Disagrees(f"{args.tier_subject_cellular} gave no rows")
        members = json.loads((args.panel_dir / "members.json").read_text())
        # `kind` is the LOCUS molecule word, which is how the committed panel's DNA/RNA
        # split was made and which this project has already recorded as wrong for 4 of the
        # 160 genomes. It is the second instrument of C3: the lineage label is computed for
        # the same genomes below and the two are compared rather than reconciled.
        types = dict(members["kind"])
        # C3. Two instruments on the same 160 records: the LOCUS molecule word the panel
        # was selected with, and the taxonomy lineage this run's scope rule uses. CLAUDE.md
        # is explicit that when two instruments disagree about a control, that is chased
        # before any result is read - 0.00% against 2.68% on one nominal null is what
        # exposed the shuffle bug. The disagreement is reported genome by genome.
        glab, gcen = label_subjects(set(types), catalog, parent)
        dis = sorted(a for a, k in types.items()
                     if ((k or "").upper() == "RNA") != (glab.get(a) == "rna"))
        man["C3_two_instruments"] = {
            "records": len(types),
            "lineage_census": gcen,
            "molecule_word_census": dict(collections.Counter(types.values())),
            "disagreements": dis,
            "n_disagreements": len(dis),
            "detail": {a: {"molecule_word": types[a], "lineage": glab.get(a)} for a in dis},
            "which_one_the_scope_rule_uses": "the lineage. The molecule word is a free-text "
                "field of one record and this project has already recorded it as wrong for "
                "4 of these 160 genomes; the lineage is the same instrument the subject "
                "labels use, so using it keeps the query side and the subject side on one "
                "definition rather than two.",
        }
        tiers_f = dr.tier_filters(args.panel_cds_hits,
                                  genome_hits=Path(args.tier_arm[0].split("=", 1)[1]
                                                   .split(",")[0]))
        man["distance"] = {"index_proteins_removed": {k: len(v) for k, v in tiers_f.items()},
                           "panel_type_labels": dict(collections.Counter(types.values())),
                           "arms": {}}
        for spec in args.tier_arm:
            arm, paths = spec.split("=", 1)
            vp, cp = (Path(x) for x in paths.split(","))
            block = {}
            for tier in ("none", "self", "id50", "id35", "id25"):
                removed = tiers_f[tier]
                viral = dr.filtered_hsps(vp, removed, {}, None)
                cellular = rc.read_hsps(cp)
                names = sorted(set(viral) | set(cellular))
                w = pbo.winning_rows(names, viral, cellular, tier_subject_cellular,
                                     overlap=overlap, margin=margin,
                                     operating_bitscore=pbo.OPERATING_BITSCORE)
                subj_t = {r["subject"] for surv in w["base"].values() for r in surv}
                lab_t, cen_t = (label_subjects(subj_t, catalog, parent) if subj_t
                                else ({}, {"subjects": 0}))
                def genome(n: str) -> str:
                    return n.split("|")[0]
                called = {genome(n) for n in w["rows"]}
                in_scope = {genome(n) for n, r in w["rows"].items()
                            if scope_keeps(n, w["base"].get(n, []), r, lab_t,
                                           variant="orthornavirae", strict=False)}
                # The query-side split is the LINEAGE, the same instrument the scope
                # rule uses on the subject side, so that one definition runs through both
                # ends of the measurement. The molecule-word split is carried beside it.
                rna_g = {g for g in types if glab.get(g) == "rna"}
                dna_g = set(types) - rna_g
                rna_w = {g for g, t in types.items() if (t or "").upper() == "RNA"}
                block[tier] = {
                    "queries": len(names),
                    "genomes_called": len(called),
                    "genomes_called_in_scope": len(in_scope),
                    "RNA_genomes_called": len(called & rna_g),
                    "RNA_genomes_called_in_scope": len(in_scope & rna_g),
                    "RNA_retention_of_the_calls": round(
                        len(in_scope & rna_g) / len(called & rna_g), 6)
                    if (called & rna_g) else None,
                    "DNA_genomes_called": len(called & dna_g),
                    "DNA_genomes_called_in_scope": len(in_scope & dna_g),
                    "RNA_genomes_called_by_the_molecule_word": len(called & rna_w),
                    "RNA_in_scope_by_the_molecule_word": len(in_scope & rna_w),
                    "subject_label_census": cen_t,
                    "index_proteins_removed": len(removed),
                }
            man["distance"]["arms"][arm] = block
            for spec2 in args.expect_tier:
                a2, nums = spec2.split(":", 1)
                if a2 != arm:
                    continue
                want = tuple(int(x) for x in nums.split("/"))
                got = tuple(block[t]["genomes_called"]
                            for t in ("none", "self", "id50", "id35", "id25"))
                if got != want:
                    raise Disagrees(
                        f"{arm}: this run's shipped-route genome counts per tier are "
                        f"{got}, the committed results/mobile_gate_distant/gate.json "
                        f"says {want}. The panel was not re-staged to the same release, "
                        f"or the cascade changed; either way no retention number here is "
                        f"readable.")
                man["distance"]["arms"][arm]["reproduces_the_committed_tiers"] = list(want)

    man["provenance"] = provenance.provenance(__file__)
    out = args.out / f"rna_only_scope_s{args.seed}.json"
    json.dump(man, out.open("w"), indent=1, sort_keys=True, default=str)
    (args.out / ".started").unlink(missing_ok=True)
    print(f"wrote {out}")


if __name__ == "__main__":
    main()
