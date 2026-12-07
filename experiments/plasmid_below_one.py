#!/usr/bin/env python3
"""Can hapax's plasmid false-call rate go below 1% without sacrificing discrimination?

Declared in `experiments/plasmid_below_one.json`, whose content hash is in every manifest
this writes.

WHY THIS IS A CURVE AND NOT A RULE. Three runs have now priced rules on this arm
(`results/plasmid_calls/`, `results/plasmid_ambiguity/`, `results/mobile_gene_gate/`) and
every one of them reported a POINT: a rate before, a rate after, and a cost in real phage
calls. A point cannot answer "below 1% without sacrificing AUROC", because the shipped
cascade already has a free parameter that reaches 1% on its own - the bitscore floor - and
sliding it is not an improvement, it is a different operating point on the same curve. So
the first thing this script computes is the curve the cascade already has, over four
candidate scores, and every arm after that is scored against it rather than against the
shipped point. That ordering is the whole design: it is the baseline-is-under-served
failure recorded as [[cognate-serve-the-baseline]], which flattered three separate
hypotheses in the sibling repository before anyone checked the baseline.

WHY THE MOBILE-GENE GATE'S REMOVALS ARE AN INPUT AND NOT RECOMPUTED. The gate
(`results/mobile_gene_gate/`, shipped in PR #93) needs a Pfam-A release and an hmmsearch of
every implicated viral subject - about three hours and 658 MB for a rule whose per-fragment
removal list is already committed. The list is read from the committed manifest, its file
hash is recorded, and the published 30-of-137 and 2-of-238 columns are asserted before any
new number is computed. Same convention `results/plasmid_ambiguity/` used for
`plasmid_calls_s1.json` and `results/mobile_gene_gate/` for `tiers.tsv`: a committed result
of a merged PR is an input with a hash, not a thing to re-derive.

WHAT A SCORE IS HERE. The cascade keeps a contig when some surviving region's viral HSP
beats every overlapping cellular rival and that HSP's subject is not itself better explained
as cellular. The HSP that does the keeping - the first by bitscore the witness does not
refuse - is the evidence the call rests on, and its fields are the only continuous
quantities the shipped route has. Scoring with the argmax HSP instead would score a row
that the cascade may have refused, which is a different rule's evidence.
"""
from __future__ import annotations

import argparse
import collections
import json
import math
import random
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))

import false_call_cut as fcc
import plasmid_calls as pc
import provenance
import region_contest as rc
import shuffle_control  # noqa: F401  (imported so the tripwire sees the shared module)

DECL = Path(__file__).resolve().parent / "plasmid_below_one.json"

#: The production floor, `classify_contigs.py --operating-bitscore`. Same constant the
#: published arms were measured at; not a default of this script's own invention.
OPERATING_BITSCORE = 50.0

#: The arms this question is about. The negative, the two positive fragment arms and the
#: whole-genome positive arm that killed the dominance rule by existing.
NEGATIVE = "neg_plasmid_b1500"
POSITIVE_DSDNA = "nonrefseq_dsDNAphage_b1500"
POSITIVE_RNA = "nonrefseq_RNA"
POSITIVE_WHOLE = "timesplit_whole"


class Disagrees(RuntimeError):
    """Raised instead of continuing from a reproduction that did not reproduce."""


# --------------------------------------------------------------------------------------
# the shipped cascade, and the row each call rests on
# --------------------------------------------------------------------------------------

def winning_rows(names, viral, cellular, subject_cellular, *, overlap, margin,
                 operating_bitscore) -> tuple[dict, dict]:
    """Per contig: the surviving HSP the witness fallback kept it on, and the census.

    The fallback asks the witness about every surviving row in bitscore order and the
    contig stands on the first row the witness does not refuse (`plasmid_calls.witness_kept`
    with `fallback=True`, which is `viral_calls.calls_from_rows`'s shipped behaviour). That
    row - not the argmax - is what the call rests on, so it is what carries the score.
    """
    base = pc.calls(names, viral, cellular, overlap=overlap, margin=margin,
                    operating_bitscore=operating_bitscore)
    rows, census = {}, collections.Counter()
    for name, surv in base.items():
        for row in sorted(surv, key=lambda r: -r["bits"]):
            call = {"subject": row["subject"], "ss": row["ss"], "se": row["se"],
                    "bits": row["bits"]}
            if fcc.witness_refuses(call, subject_cellular, overlap=overlap,
                                   margin=margin) is None:
                rows[name] = dict(row, n_surviving=len(surv),
                                  n_subjects=len({r["subject"] for r in surv}))
                census["kept"] += 1
                break
        else:
            census["refused_by_the_witness"] += 1
    return {"base": base, "rows": rows, "census": dict(census)}


def scores(row: dict) -> dict[str, float]:
    """The four declared scores for one winning HSP.

    R4 is the region contest's own margin, which the contest thresholds at 0 and has never
    reported as a continuous quantity. Where no cellular protein overlaps the region at all
    the rival is scored as 0 bits, which is the contest's own reading of that stratum -
    `no_cellular_hit_over_the_region` passes unconditionally. The restriction to calls that
    DO have a rival is reported separately as `R4_rivalled_only`, because pooling a
    "nothing contested this" with a "it beat something by 2 bits" is the kind of average
    this repo keeps having to unpick.
    """
    rival = float(row.get("rival_bits", 0.0))
    return {
        "R1_bits": row["bits"],
        "R2_pident": row["pident"],
        "R3_bits_per_aln_aa": row["bits"] / row["aln"] if row["aln"] else 0.0,
        "R4_contest_margin": row["bits"] - rival,
    }


SCORE_KEYS = ("R1_bits", "R2_pident", "R3_bits_per_aln_aa", "R4_contest_margin")


# --------------------------------------------------------------------------------------
# ROC, AUROC, operating points
# --------------------------------------------------------------------------------------

def auroc(pos: list[float], npos: int, neg: list[float], nneg: int) -> float:
    """Mann-Whitney U with ties at half credit, over the ASKED denominators.

    A query the route makes no call on scores below every scored query rather than being
    dropped: a tool that declines half an arm and ranks the rest perfectly does not have an
    AUROC of 1, and both published tools decline part of these arms. The absent queries are
    therefore padded in at a score of -inf, not omitted - which is the `asked` versus
    `answered` distinction `experiments/public_bench_tools.py` exists to keep.
    """
    if any(x != x for x in pos) or any(x != x for x in neg):
        raise ValueError(
            "a NaN was passed to auroc. Every comparison against a NaN is False, so a "
            "sorted list holding one is not sorted and every threshold count downstream "
            "is arbitrary. Decide what the NaN means at the parser, not here.")
    if npos < len(pos) or nneg < len(neg):
        raise ValueError(f"more scores ({len(pos)}/{len(neg)}) than queries asked "
                         f"({npos}/{nneg}); a denominator smaller than its own numerator "
                         f"means the arm and the score table are different populations")
    import bisect
    sn = sorted(neg)
    n_absent_neg = nneg - len(neg)
    total = 0.0
    for x in pos:
        lo = bisect.bisect_left(sn, x)
        hi = bisect.bisect_right(sn, x)
        total += n_absent_neg + lo + 0.5 * (hi - lo)
    # the positives the route made no call on: they tie with every absent negative and lose
    # to every scored one
    total += (npos - len(pos)) * (0.5 * n_absent_neg)
    return total / (npos * nneg)


def auroc_ci(pos: list[float], npos: int, neg: list[float], nneg: int, *,
             draws: int, rng: random.Random) -> dict:
    """A bootstrap range over the two arms' queries, resampled with their absences.

    The absences are resampled too - a bootstrap over the SCORED queries only would be a
    range for a different population than the one the point estimate is over.
    """
    p = pos + [-math.inf] * (npos - len(pos))
    n = neg + [-math.inf] * (nneg - len(neg))
    vals = []
    for _ in range(draws):
        bp = [p[rng.randrange(len(p))] for _ in range(len(p))]
        bn = [n[rng.randrange(len(n))] for _ in range(len(n))]
        fp = [x for x in bp if x != -math.inf]
        fn = [x for x in bn if x != -math.inf]
        vals.append(auroc(fp, len(bp), fn, len(bn)))
    vals.sort()
    return {"draws": draws, "p2.5": round(vals[int(0.025 * draws)], 4),
            "p50": round(vals[draws // 2], 4), "p97.5": round(vals[int(0.975 * draws)], 4)}


def roc(pos: dict, npos: int, neg: dict, nneg: int, key: str) -> list[dict]:
    """The full curve: one point per distinct score among the negatives, plus the extremes."""
    ps = sorted((v[key] for v in pos.values()), reverse=True)
    ns = sorted((v[key] for v in neg.values()), reverse=True)
    if any(x != x for x in ps + ns):
        raise ValueError(f"a NaN reached roc on key {key!r}; see auroc")
    import bisect
    thresholds = sorted({*ns, *ps}, reverse=True)
    out = [{"threshold": None, "neg_rate": 0.0, "pos_recall": 0.0}]
    pa = sorted(ps)
    na = sorted(ns)
    for t in thresholds:
        np_ = len(pa) - bisect.bisect_left(pa, t)
        nn = len(na) - bisect.bisect_left(na, t)
        out.append({"threshold": round(t, 4), "neg_called": nn,
                    "neg_rate": round(nn / nneg, 6),
                    "pos_called": np_, "pos_recall": round(np_ / npos, 6)})
    return out


def operating_point(pos: dict, npos: int, neg: dict, nneg: int, key: str, *,
                    below: float, extra: dict | None = None) -> dict | None:
    """The highest-recall threshold whose negative rate is strictly below `below`.

    Walking down from the top rather than up from the bottom: the question is how much
    recall survives the constraint, so the answer is the LOOSEST threshold that satisfies
    it, not the first one tried.
    """
    import bisect
    na = sorted(v[key] for v in neg.values())
    pa = sorted(v[key] for v in pos.values())
    if any(x != x for x in na + pa):
        raise ValueError(f"a NaN reached operating_point on key {key!r}; see auroc")
    best = None
    # A threshold above every score is a candidate: "call nothing" satisfies any
    # constraint, at zero recall. Without it a tool that cannot reach the constraint with
    # any positive call reads `unreachable`, which conflates "no threshold satisfies this"
    # with "satisfying it costs every call" - and those are different answers about a tool.
    ceiling = max([*na, *pa], default=0.0) + 1.0
    for t in sorted({*na, *pa, ceiling}):
        nn = len(na) - bisect.bisect_left(na, t)
        if nn / nneg < below:
            np_ = len(pa) - bisect.bisect_left(pa, t)
            best = {"threshold": round(t, 4), "neg_called": nn,
                    "neg_rate": round(nn / nneg, 6),
                    "pos_called": np_, "pos_recall": round(np_ / npos, 6)}
            if extra:
                for name, (sub, subn) in extra.items():
                    c = sum(1 for v in sub.values() if v[key] >= t)
                    best[name] = {"called": c, "rate": round(c / subn, 6), "asked": subn}
            break
    return best


# --------------------------------------------------------------------------------------
# inputs that are committed results of merged PRs
# --------------------------------------------------------------------------------------

def committed_gate(path: Path, point: str) -> dict:
    """The mobile-gene gate's per-fragment removals, read from PR #90's committed manifest.

    `point` is the declared production arm key. The published columns are asserted by the
    caller before anything new is computed; this function only reads.
    """
    d = json.loads(path.read_text())
    out = {}
    for arm, block in d["arms"].items():
        if point not in block["arms"]:
            raise Disagrees(f"{path}: arm {arm} has no gate arm {point!r}; the production "
                            f"point this run reads is not the one that manifest holds")
        out[arm] = {"removed": set(block["arms"][point]["removed"]),
                    "shipped_before_the_gate": set(block["the_calls_the_shipped_route_reports"])}
    return {"path": str(path), "sha256": provenance._sha(path),
            "production_point": point, "by_arm": out,
            "declaration_sha256": d.get("declaration_sha256")}


def clean_tier(path: Path) -> dict:
    """The adjudicable stratum of results/plasmid_ambiguity/: fragment -> tier."""
    lines = [l.rstrip("\n").split("\t") for l in path.open()]
    hdr = lines[0]
    rows = [dict(zip(hdr, r)) for r in lines[1:]]
    clean = {r["fragment"] for r in rows if r["tier"].startswith("clean")}
    if not clean:
        raise Disagrees(f"{path}: no fragment is in a clean tier, so the adjudicable "
                        f"denominator would be zero while every rate still prints")
    return {"path": str(path), "sha256": provenance._sha(path),
            "clean": clean, "asked": len(rows)}


# --------------------------------------------------------------------------------------
# the published tools, as curves rather than points
# --------------------------------------------------------------------------------------

def genomad_table(outdir: Path) -> dict:
    """geNomad's per-sequence aggregated scores and its per-gene marker classes.

    TWO FILES, TWO DIFFERENT QUESTIONS, and the published rate comes from neither of them
    directly. `*_virus_summary.tsv` is what `opensource_bench_report.PARSERS["genomad"]`
    counts as a CALL - the default preset's post-classification filters - and it is the
    thing that must reproduce at 0.6% before any recall from this run is quotable. The
    aggregated classification table holds a `virus_score` for EVERY sequence the tool
    scored, which is what a curve needs; a sequence in the summary is one whose score
    passed the preset, so reading the curve off the summary would read a curve that has
    already been thresholded.

    `*_provirus_aggregated_classification.tsv` is excluded BY NAME: `find-proviruses`
    writes a second table whose rows are regions, not sequences, whenever a tailed phage is
    in the arm, and counting its rows would inflate the denominator with regions. That trap
    cost results/dna_arm/ a run and is recorded in TOOLS.md.
    """
    agg = [p for p in outdir.rglob("*_aggregated_classification.tsv")
           if "_provirus_" not in p.name]
    if len(agg) != 1:
        raise Disagrees(f"{outdir}: expected one aggregated classification table, found "
                        f"{[str(p) for p in agg]}. A half-built geNomad directory scans "
                        f"cleanly and reads as zero calls.")
    scored = {}
    with agg[0].open() as fh:
        hdr = fh.readline().rstrip("\n").split("\t")
        for line in fh:
            r = dict(zip(hdr, line.rstrip("\n").split("\t")))
            scored[r["seq_name"]] = {"virus_score": float(r["virus_score"]),
                                     "plasmid_score": float(r["plasmid_score"]),
                                     "chromosome_score": float(r["chromosome_score"])}
    genes = collections.defaultdict(list)
    gt = [p for p in outdir.rglob("*_genes.tsv") if "_provirus_" not in p.name]
    for path in gt:
        with path.open() as fh:
            hdr = fh.readline().rstrip("\n").split("\t")
            for line in fh:
                r = dict(zip(hdr, line.rstrip("\n").split("\t")))
                seq = r["gene"].rsplit("_", 1)[0]
                genes[seq].append({
                    "gene": r["gene"], "marker": r.get("marker", "NA"),
                    "start": int(r["start"]) if r.get("start", "").strip() else None,
                    "end": int(r["end"]) if r.get("end", "").strip() else None,
                    "v": _f(r.get("virus_hallmark")), "p": _f(r.get("plasmid_hallmark")),
                    "uscg": _f(r.get("uscg")),
                    "uscg_id": r.get("uscg", "0")})
    if not genes:
        raise Disagrees(f"{outdir}: no gene table was read, so every per-gene arm would "
                        f"report zero evidence while looking measured")
    comp = {}
    for which, pat in (("marker", "*_marker_classification.tsv"),
                       ("nn", "*_nn_classification.tsv")):
        f = [q for q in outdir.rglob(pat) if "_provirus_" not in q.name]
        if len(f) != 1:
            raise Disagrees(f"{outdir}: expected one {pat}, found {len(f)}. geNomad's two "
                            f"component scores are the only way its decision rule can be "
                            f"ablated from outside, which SPEC 12.13 records as impossible "
                            f"- it is possible, and only because both tables are written.")
        tbl = {}
        with f[0].open() as fh:
            hdr = fh.readline().rstrip("\n").split("\t")
            for line in fh:
                r = dict(zip(hdr, line.rstrip("\n").split("\t")))
                tbl[r["seq_name"]] = {"virus_score": float(r["virus_score"]),
                                      "plasmid_score": float(r["plasmid_score"]),
                                      "chromosome_score": float(r["chromosome_score"])}
        comp[which] = tbl
    return {"scored": scored, "genes": dict(genes), "components": comp,
            "gene_tables": sorted(str(p.name) for p in gt)}


def marker_metadata(path: Path) -> dict:
    """geNomad's own per-marker specificity, from its database metadata.

    `SPM_C/P/V` are the authors' specificity measure of a marker for chromosome, plasmid
    and virus, and `SPECIFICITY_CLASS` their own label. This is the per-gene plasmid
    evidence arm O needs, and reading it is what makes arm O an ORACLE rather than another
    proxy: it is the comparator's own curated answer to "is this gene a plasmid gene",
    over 227,897 markers.

    The gene table itself carries NO per-class score - only a marker name and two hallmark
    flags - so an arm that read `virus_score` off a gene row would read zero for every
    gene, refuse nothing, and report a clean inert result. That is the control-that-cannot-
    fail defect this repo keeps finding, and it is why the positive census C4 counts genes
    whose marker was RESOLVED, not genes that exist.
    """
    out = {}
    with path.open() as fh:
        hdr = fh.readline().rstrip("\n").split("\t")
        for line in fh:
            r = dict(zip(hdr, line.rstrip("\n").split("\t")))
            out[r["MARKER"]] = {
                "c": _f(r["SPM_C"]), "p": _f(r["SPM_P"]), "v": _f(r["SPM_V"]),
                "klass": r["SPECIFICITY_CLASS"],
                "plasmid_hallmark": _f(r["PLASMID_HALLMARK"]),
                "virus_hallmark": _f(r["VIRUS_HALLMARK"]),
                "description": r.get("ANNOTATION_DESCRIPTION", "NA")}
    if len(out) < 1000:
        raise Disagrees(f"{path} yielded {len(out)} markers; geNomad 1.7's database holds "
                        f"227,897, so this is not that file and arm O would be an oracle "
                        f"with nothing in it")
    return out


def with_marker_scores(genes: list[dict], meta: dict) -> list[dict]:
    """Attach the marker's curated specificity to each gene, and say which resolved."""
    out = []
    for g in genes:
        m = meta.get(g["marker"])
        out.append(dict(g, pscore=m["p"] if m else 0.0, vscore=m["v"] if m else 0.0,
                        cscore=m["c"] if m else 0.0,
                        p=m["plasmid_hallmark"] if m else 0.0,
                        v=m["virus_hallmark"] if m else 0.0,
                        resolved=bool(m), klass=m["klass"] if m else "unmarked"))
    return out


def _f(x) -> float:
    try:
        return float(x)
    except (TypeError, ValueError):
        return 0.0


def vs2_table(outdir: Path) -> tuple[dict, dict]:
    """VirSorter2's per-sequence `max_score`, for its own curve, plus a NaN census.

    THE NaN IS NOT COSMETIC AND IT IS WHY THIS RETURNS A CENSUS. VirSorter2 writes
    `max_score = nan` for some rows of its own call table - 3 of 115 on the plasmid arm
    here. Every comparison against a NaN is False, so a sorted list holding one is not
    sorted, `bisect` returns arbitrary positions, and every threshold count for that tool
    is quietly wrong. Before this was caught, that produced "VirSorter2 reads 11.25% recall
    at 0.30% plasmid" - a headline that the tool beats hapax in the low-false-call corner,
    built on three NaNs.

    A NaN row is scored at +inf, not dropped and not zeroed. The tool WROTE it into the
    table it calls from, so it is a call at that tool's own preset; dropping it would rank
    it below every scored query and flatter the tool on the negative arm, and zeroing it
    would put it at the bottom of its own call list. The count is returned so the choice
    is visible in the manifest rather than buried in a parser.
    """
    hits = list(outdir.rglob("final-viral-score.tsv"))
    if len(hits) != 1:
        raise Disagrees(f"{outdir}: expected one final-viral-score.tsv, found {len(hits)}")
    out, nan_rows = {}, []
    with hits[0].open() as fh:
        hdr = fh.readline().rstrip("\n").split("\t")
        if "max_score" not in hdr:
            raise Disagrees(f"{hits[0]} has no max_score column; its header is {hdr}")
        for line in fh:
            r = dict(zip(hdr, line.rstrip("\n").split("\t")))
            name = r["seqname"].split("||")[0]
            raw = r.get("max_score", "")
            s = _f(raw)
            if s != s:  # NaN
                nan_rows.append(name)
                s = math.inf
            # One sequence can appear twice - a full-length row and a provirus row. The
            # tool's own call is the better of them, so the curve takes the max rather than
            # the last seen, which would depend on file order.
            out[name] = max(s, out.get(name, -math.inf))
    return out, {"rows_with_a_nan_max_score": len(nan_rows),
                 "names": sorted(nan_rows)[:20],
                 "scored_at": "+inf, because the tool wrote them into its own call table"}


# --------------------------------------------------------------------------------------
# arm O: the oracle ceiling, and arm G's aggregation grid over any per-gene annotation
# --------------------------------------------------------------------------------------

#: The declared aggregation rules. Each takes a fragment's per-gene plasmid/viral evidence
#: and says whether the fragment leans plasmid, i.e. whether the viral call is refused.
def aggregation_grid(genes: list[dict], *, called_span: tuple[int, int] | None,
                     exclude_called_gene: bool) -> dict[str, bool]:
    """Every declared aggregation of one fragment's gene-level evidence.

    `exclude_called_gene` drops the gene overlapping the region hapax called before
    aggregating. That arm exists because the alternative is close to circular: the called
    region is where hapax found viral protein homology, so a rule that reads the called
    gene's own plasmid score is partly reading hapax's own evidence back. It is the same
    reasoning `results/plasmid_ambiguity/` used to tier on OFF-fragment evidence only.
    """
    gs = list(genes)
    # REFUSE a gene list that has not been through `with_marker_scores`. The gene table
    # carries no per-class score of its own, so reading `pscore` off a raw row with `.get`
    # would score every gene zero: the grid would run, the manifest would fill, and the
    # oracle ceiling would read "no rule removes anything" for a reason with nothing to do
    # with plasmids. The fallback is the bug - the shuffle rule, one level down.
    for g in gs:
        if "pscore" not in g:
            raise Disagrees(
                "aggregation_grid was handed a raw gene row with no marker specificity "
                "attached. Pass it through with_marker_scores first; a gene whose marker "
                "was never looked up scores zero on every class and refuses nothing while "
                "reading as a measurement.")
    if exclude_called_gene and called_span:
        qs, qe = called_span
        gs = [g for g in gs if not _gene_overlaps(g, qs, qe)]
    if not gs:
        return {k: False for k in AGG_RULES}
    plasmid = [g for g in gs if g["pscore"] > g["vscore"] and g["pscore"] > g["cscore"]]
    viral = [g for g in gs if g["vscore"] > g["pscore"] and g["vscore"] > g["cscore"]]
    return {
        "any_plasmid_gene": bool(plasmid),
        "plasmid_genes_outnumber_viral": len(plasmid) > len(viral),
        "plasmid_score_sum_exceeds_viral": sum(g["pscore"] for g in gs)
                                           > sum(g["vscore"] for g in gs),
        "a_plasmid_hallmark": any(g["p"] for g in gs),
    }


AGG_RULES = ("any_plasmid_gene", "plasmid_genes_outnumber_viral",
             "plasmid_score_sum_exceeds_viral", "a_plasmid_hallmark")


def _gene_overlaps(g: dict, qs: int, qe: int) -> bool:
    """Whether a geNomad gene id's coordinates overlap a query span.

    geNomad names a gene `<seq>_<n>` and its own table carries start/end; where the table
    did not, the gene cannot be placed and is kept rather than dropped - dropping an
    unplaceable gene would quietly make `exclude_called_gene` into `exclude_nothing`.
    """
    s, e = g.get("start"), g.get("end")
    if s is None or e is None:
        return False
    return min(e, qe) - max(s, qs) >= 0


# --------------------------------------------------------------------------------------
# arm S: the supervised classifier, on splits grouped by source record
# --------------------------------------------------------------------------------------

#: Features derived from the subject's free-text product description are named here and
#: dropped in the second pass. The index's product field contains the word `plasmid`, so a
#: name-derived feature can encode the label by construction - the defect
#: [[cognate-control-must-be-able-to-fail]] records as a control that could not fail.
NAME_DERIVED = ("is_mobile_product", "is_virion_product", "is_hypothetical_product")


def features(row: dict, *, product: str, has_rival: bool) -> dict[str, float]:
    """One call's evidence, as the numbers the cascade already has in hand."""
    s = scores(row)
    low = (product or "").lower()
    return {
        **s,
        "aln_aa": float(row["aln"]),
        "log_evalue": -math.log10(row["evalue"]) if row["evalue"] > 0 else 300.0,
        "n_surviving": float(row.get("n_surviving", 1)),
        "n_subjects": float(row.get("n_subjects", 1)),
        "has_cellular_rival": 1.0 if has_rival else 0.0,
        "subject_span_aa": float(row["se"] - row["ss"] + 1),
        "is_mobile_product": 1.0 if any(w in low for w in pc.mobile_words()) else 0.0,
        "is_virion_product": 1.0 if any(
            w in low for w in ("capsid", "tail", "portal", "terminase", "baseplate")) else 0.0,
        "is_hypothetical_product": 1.0 if "hypothetical" in low else 0.0,
    }


def group_of(name: str) -> str:
    """The source record a fragment came from: `ACC.V|b1500|start` -> `ACC.V`.

    A grouped split has to hold out RECORDS, not fragments: two fragments of one plasmid
    share its gene content, so a fragment-level split trains and tests on the same
    sequence. Every arm here draws one fragment per record, so the grouping is a no-op on
    these two arms and is applied anyway - the whole-genome arm and any future multi-
    fragment draw need it, and a split whose grouping is correct only by accident is the
    shape of leak this repo has paid for.
    """
    return name.split("|", 1)[0]


def logistic(X: list[list[float]], y: list[int], *, iters: int, lr: float,
             l2: float) -> list[float]:
    """Plain batch gradient descent on standardised features, no dependency.

    sklearn is not pinned in requirements.txt and a model that cannot be re-run from the
    committed tree is a number without provenance. Standardisation happens in the caller,
    on the TRAINING fold only.
    """
    n, d = len(X), len(X[0])
    w = [0.0] * (d + 1)
    for _ in range(iters):
        g = [0.0] * (d + 1)
        for xi, yi in zip(X, y):
            z = w[0] + sum(w[j + 1] * xi[j] for j in range(d))
            p = 1.0 / (1.0 + math.exp(-max(-30.0, min(30.0, z))))
            e = p - yi
            g[0] += e
            for j in range(d):
                g[j + 1] += e * xi[j]
        w[0] -= lr * g[0] / n
        for j in range(d):
            w[j + 1] -= lr * (g[j + 1] / n + l2 * w[j + 1])
    return w


def predict(w: list[float], xi: list[float]) -> float:
    z = w[0] + sum(w[j + 1] * xi[j] for j in range(len(xi)))
    return 1.0 / (1.0 + math.exp(-max(-30.0, min(30.0, z))))


def grouped_cv(rows: list[dict], keys: list[str], *, folds: int,
               rng: random.Random, iters: int, lr: float, l2: float) -> dict:
    """Out-of-fold scores with whole source records held out, plus the degeneracy census.

    The census is not optional: a near-constant model reads at the baseline ceiling and
    looks like a result ([[cognate-degenerate-model-trap]]). Per fold it reports the mean
    and spread of the predicted probability on the held-out side, so a model that answers
    the same thing for everything is visible in the table rather than inferred from it.
    """
    groups = sorted({r["group"] for r in rows})
    rng.shuffle(groups)
    assign = {g: i % folds for i, g in enumerate(groups)}
    oof, census = {}, []
    for f in range(folds):
        tr = [r for r in rows if assign[r["group"]] != f]
        te = [r for r in rows if assign[r["group"]] == f]
        if not tr or not te:
            continue
        mu = [sum(r["x"][j] for r in tr) / len(tr) for j in range(len(keys))]
        sd = [(sum((r["x"][j] - mu[j]) ** 2 for r in tr) / len(tr)) ** 0.5 or 1.0
              for j in range(len(keys))]
        Xtr = [[(r["x"][j] - mu[j]) / sd[j] for j in range(len(keys))] for r in tr]
        w = logistic(Xtr, [r["y"] for r in tr], iters=iters, lr=lr, l2=l2)
        ps = []
        for r in te:
            xs = [(r["x"][j] - mu[j]) / sd[j] for j in range(len(keys))]
            p = predict(w, xs)
            oof[r["name"]] = p
            ps.append(p)
        census.append({"fold": f, "n_train": len(tr), "n_test": len(te),
                       "predicted_mean": round(sum(ps) / len(ps), 4),
                       "predicted_min": round(min(ps), 4),
                       "predicted_max": round(max(ps), 4),
                       "spread": round(max(ps) - min(ps), 4)})
    return {"oof": oof, "per_fold": census, "features": keys,
            "n_groups": len(groups), "folds": folds}


# --------------------------------------------------------------------------------------
# the run
# --------------------------------------------------------------------------------------

def read_arm(sets: Path, arm: str) -> list[str]:
    fa = sets / "arms" / f"{arm}.fna"
    if not fa.exists():
        raise SystemExit(f"{fa} is missing")
    return [l[1:].split()[0] for l in fa.open() if l.startswith(">")]


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--sets", type=Path, required=True)
    ap.add_argument("--protein", type=Path, required=True,
                    help="public_bench_tools.py --out, holding calls_protein_tier_<idx>_<arm>.tsv")
    ap.add_argument("--rivals", type=Path, required=True,
                    help="plasmid_calls.py --out, holding rivals_cellular_name_<arm>.tsv")
    ap.add_argument("--subject-cellular", type=Path, required=True)
    ap.add_argument("--viral-faa", type=Path, required=True)
    ap.add_argument("--gate", type=Path, required=True,
                    help="results/mobile_gene_gate/mobile_gene_gate_plasmid_s1.json, an INPUT")
    ap.add_argument("--gate-point", default="S_mobile_strict_Hsubject")
    ap.add_argument("--tiers", type=Path, required=True,
                    help="results/plasmid_ambiguity/tiers.tsv, an INPUT")
    ap.add_argument("--index", default="r222")
    ap.add_argument("--arm", action="append", default=[], required=True)
    ap.add_argument("--genomad", action="append", default=[], metavar="ARM=DIR")
    ap.add_argument("--genomad-marker-metadata", type=Path, default=None,
                    help="genomad_db/genomad_marker_metadata.tsv: arm O's oracle")
    ap.add_argument("--genomad-reduced", action="append", default=[], metavar="ARM=DIR")
    ap.add_argument("--virsorter", action="append", default=[], metavar="ARM=DIR")
    ap.add_argument("--divergence-grid", type=Path, default=None,
                    help="results/rna_margin/rule.json, an INPUT: the committed bitscore "
                         "grid against the 152-genome divergent panel, which is what "
                         "prices an operating point where this project operates")
    ap.add_argument("--expect", action="append", default=[], metavar="ARM:BEFORE/CONTEST/SHIPPED/GATED")
    ap.add_argument("--bootstrap", type=int, default=2000)
    ap.add_argument("--folds", type=int, default=5)
    ap.add_argument("--iters", type=int, default=400)
    ap.add_argument("--lr", type=float, default=0.5)
    ap.add_argument("--l2", type=float, default=0.01)
    ap.add_argument("--out", type=Path, required=True)
    ap.add_argument("--seed", type=int, default=1)
    args = ap.parse_args()

    args.out.mkdir(parents=True, exist_ok=True)
    rng = random.Random(args.seed)
    overlap, margin = rc.production_point()
    gate = committed_gate(args.gate, args.gate_point)
    tiers = clean_tier(args.tiers)
    subject_cellular = rc.read_hsps(args.subject_cellular, program="diamond_blastp")
    if not subject_cellular:
        raise Disagrees(f"{args.subject_cellular} gave no subject-side rows. An empty "
                        f"witness table keeps every call and reads as 'the witness removed "
                        f"nothing', which is the confusion this repo has shipped twice.")

    man = {
        "seed": args.seed,
        "declaration": {"path": DECL.name, "sha256": provenance._sha(DECL)},
        "index": args.index,
        "production_point": {"overlap": overlap, "margin_bits": margin},
        "operating_bitscore": OPERATING_BITSCORE,
        "inputs_that_are_committed_results": {
            "mobile_gene_gate": {k: v for k, v in gate.items() if k != "by_arm"},
            "plasmid_ambiguity_tiers": {k: v for k, v in tiers.items() if k != "clean"},
        },
        "subject_cellular": {"path": str(args.subject_cellular),
                             "subjects_with_a_cellular_hit": len(subject_cellular)},
        "arms": {},
    }

    expect = {}
    for spec in args.expect:
        arm, nums = spec.split(":", 1)
        expect[arm] = tuple(int(x) for x in nums.split("/"))

    # ---- the cascade over every arm, and the row each call rests on -------------------
    cascade: dict[str, dict] = {}
    for arm in args.arm:
        names = read_arm(args.sets, arm)
        vt = args.protein / f"calls_protein_tier_{args.index}_{arm}.tsv"
        rt = args.rivals / f"rivals_cellular_name_{arm}.tsv"
        for p in (vt, rt):
            if not p.exists():
                raise SystemExit(f"{p} is missing; every arm would read as zero calls "
                                 f"while looking like a measurement")
        viral = rc.read_hsps(vt)
        cellular = rc.read_hsps(rt)
        w = winning_rows(names, viral, cellular, subject_cellular, overlap=overlap,
                         margin=margin, operating_bitscore=OPERATING_BITSCORE)
        before = sum(1 for n in names if viral.get(n)
                     and max(v["bits"] for v in viral[n]) >= OPERATING_BITSCORE)
        removed = gate["by_arm"].get(arm, {}).get("removed", set())
        gated = {n: r for n, r in w["rows"].items() if n not in removed}
        col = (before, len(w["base"]), len(w["rows"]), len(gated))
        if arm in expect and col != expect[arm]:
            raise Disagrees(
                f"{arm}: this run reads before/contest/shipped/gated = {col}, the "
                f"declaration's published column is {expect[arm]}. Nothing new is computed "
                f"from a cascade that does not reproduce.")
        if arm in gate["by_arm"]:
            published = gate["by_arm"][arm]["shipped_before_the_gate"]
            same = set(w["rows"]) == published
            if not same:
                man.setdefault("reproduction_differences", {})[arm] = {
                    "only_here": sorted(set(w["rows"]) - published)[:20],
                    "only_published": sorted(published - set(w["rows"]))[:20],
                    "n_only_here": len(set(w["rows"]) - published),
                    "n_only_published": len(published - set(w["rows"]))}
        cascade[arm] = {"names": names, "viral": viral, "cellular": cellular,
                        "rows": gated, "pre_gate": w["rows"], "base": w["base"],
                        "census": w["census"], "column": col,
                        "gate_removed": sorted(removed)}
        # The near-exact leak census, the class results/public_bench/ defines: >=95%
        # identity over >=50 aligned residues. It is reported per arm because this
        # population is declared `measured_leaky_for_hapax` - the VirSorter2 deposit's
        # contigs were curated into RefSeq viral after its paper - and a leak on the
        # POSITIVE arm flatters hapax's recall, so any comparison hapax loses while leaking
        # is a stronger result than the same comparison clean.
        near = sum(1 for n in names if any(h["pident"] >= 95.0 and h["aln"] >= 50
                                           for h in viral.get(n, [])))
        man["arms"][arm] = {
            "asked": len(names), "protein_tier": before,
            "near_exact_leak_census": {
                "queries_with_a_>=95%_identity_hit_over_>=50_aa": near,
                "share": round(near / len(names), 6) if names else None,
                "the_ceiling_this_puts_on_the_curve": round(before / len(names), 6)
                if names else None},
            "contest_survivors": len(w["base"]), "after_the_witness": len(w["rows"]),
            "after_the_gate": len(gated),
            "rate_after_the_gate": round(len(gated) / len(names), 6) if names else None,
            "witness_census": w["census"],
            "gate_removed": len(removed),
        }
    json.dump({"placeholder": True}, (args.out / ".started").open("w"))

    # ---- arm R: the reference curve ---------------------------------------------------
    neg = {n: scores(r) for n, r in cascade[NEGATIVE]["rows"].items()}
    nneg = len(cascade[NEGATIVE]["names"])
    clean_names = tiers["clean"]
    neg_clean = {n: v for n, v in neg.items() if n in clean_names}
    nclean = len(clean_names)
    man["arm_R_the_reference_curve"] = {
        "what_a_score_is": "the winning surviving HSP after the shipped four-stage "
                           "cascade; a query with no call ranks below every scored query.",
        "denominators": {"negative_as_labelled": nneg, "negative_clean_tier": nclean},
        "by_positive_arm": {},
    }
    for parm in (POSITIVE_DSDNA, POSITIVE_RNA, POSITIVE_WHOLE):
        if parm not in cascade:
            continue
        pos = {n: scores(r) for n, r in cascade[parm]["rows"].items()}
        npos = len(cascade[parm]["names"])
        block = {"asked": npos, "called": len(pos), "by_score": {}}
        for key in SCORE_KEYS:
            pv = [v[key] for v in pos.values()]
            nv = [v[key] for v in neg.values()]
            nvc = [v[key] for v in neg_clean.values()]
            block["by_score"][key] = {
                "auroc_as_labelled": round(auroc(pv, npos, nv, nneg), 4),
                "auroc_clean_tier": round(auroc(pv, npos, nvc, nclean), 4),
                "auroc_bootstrap_as_labelled": auroc_ci(pv, npos, nv, nneg,
                                                        draws=args.bootstrap, rng=rng),
                "at_1pct": operating_point(pos, npos, neg, nneg, key, below=0.01,
                                           extra={"clean_tier": (neg_clean, nclean)}),
                "at_0.6pct": operating_point(pos, npos, neg, nneg, key, below=0.006,
                                             extra={"clean_tier": (neg_clean, nclean)}),
                "shipped_point": {"neg_called": len(neg), "neg_rate": round(len(neg) / nneg, 6),
                                  "neg_clean_rate": round(len(neg_clean) / nclean, 6),
                                  "pos_called": len(pos),
                                  "pos_recall": round(len(pos) / npos, 6)},
            }
        if parm == POSITIVE_DSDNA:
            block["roc_R1"] = roc(pos, npos, neg, nneg, "R1_bits")
            block["roc_R4"] = roc(pos, npos, neg, nneg, "R4_contest_margin")
        man["arm_R_the_reference_curve"]["by_positive_arm"][parm] = block

    # ---- arm T: the published tools, as curves on the same two arms -------------------
    def spec(items):
        out = {}
        for it in items:
            a, d = it.split("=", 1)
            out[a] = Path(d)
        return out

    gm = spec(args.genomad)
    gm_red = spec(args.genomad_reduced)
    vs = spec(args.virsorter)
    tools = {}
    if gm:
        tools["genomad_full_markers"] = {a: genomad_table(d) for a, d in gm.items()}
    if gm_red:
        tools["genomad_reduced_markers"] = {a: genomad_table(d) for a, d in gm_red.items()}
    vs_nan = {}
    if vs:
        # VirSorter2's `final-viral-score.tsv` holds the sequences that PASSED
        # `--min-score 0.5`, not every sequence it scored, so its curve exists only ABOVE
        # its own preset. Everything below that threshold is unavailable from outside and
        # the AUROC here is therefore a LOWER bound for that tool: the queries it does not
        # list are padded in at -inf, which is right for a thresholded score and wrong for
        # a tool that would have ranked them. SPEC 12.18 already records that its scored
        # set is not recoverable from its committed output; this is the same limit.
        tools["virsorter2"] = {}
        for a, d in vs.items():
            tbl, census = vs2_table(d)
            vs_nan[a] = census
            tools["virsorter2"][a] = {"scored": {k: {"max_score": v}
                                                 for k, v in tbl.items()}}
    armT = {"virsorter2_note": "VirSorter2's score table is its CALL table, so its curve "
                               "exists only above its own --min-score 0.5 preset and its "
                               "AUROC here is a lower bound. SPEC 12.18 records the same "
                               "limit for its scored set.",
            "note": "every tool scored over the SAME arms, with `asked` as the denominator "
                    "and a query the tool declined ranking below every scored query.",
            "tools": {}}
    for tool, byarm in tools.items():
        key = "virus_score" if tool.startswith("genomad") else "max_score"
        if NEGATIVE not in byarm:
            armT["tools"][tool] = {"refused": f"no {NEGATIVE} directory was supplied, so "
                                             f"this tool has no negative arm and every "
                                             f"rate would be a recall without a cost"}
            continue
        tneg = {k: {key: v[key]} for k, v in byarm[NEGATIVE]["scored"].items()}
        tnegc = {k: v for k, v in tneg.items() if k in clean_names}
        block = {"answered_negative": len(tneg), "asked_negative": nneg, "by_positive_arm": {}}
        for parm in (POSITIVE_DSDNA, POSITIVE_RNA):
            if parm not in byarm:
                continue
            npos = len(cascade[parm]["names"]) if parm in cascade else None
            if npos is None:
                continue
            tpos = {k: {key: v[key]} for k, v in byarm[parm]["scored"].items()}
            pv = [v[key] for v in tpos.values()]
            nv = [v[key] for v in tneg.values()]
            nvc = [v[key] for v in tnegc.values()]
            block["by_positive_arm"][parm] = {
                "asked": npos, "answered": len(tpos),
                "auroc_as_labelled": round(auroc(pv, npos, nv, nneg), 4),
                "auroc_clean_tier": round(auroc(pv, npos, nvc, nclean), 4),
                "auroc_bootstrap_as_labelled": auroc_ci(pv, npos, nv, nneg,
                                                        draws=args.bootstrap, rng=rng),
                "at_1pct": operating_point(tpos, npos, tneg, nneg, key, below=0.01,
                                           extra={"clean_tier": (tnegc, nclean)}),
                "at_0.6pct": operating_point(tpos, npos, tneg, nneg, key, below=0.006,
                                             extra={"clean_tier": (tnegc, nclean)}),
                "roc": roc(tpos, npos, tneg, nneg, key),
            }
        armT["tools"][tool] = block
        # geNomad's own decision rule, ABLATED from outside - which SPEC 12.13 records as
        # impossible for these tools. It is possible for geNomad alone, and only because
        # `marker-classification` and `nn-classification` each write their own table: one
        # is gene-level marker aggregation, the other a nucleotide neural network, and the
        # shipped score is a blend. Which of the two carries the advantage decides whether
        # the advantage is a mechanism hapax could copy.
        if tool.startswith("genomad") and "components" in byarm[NEGATIVE]:
            for comp in ("marker", "nn"):
                cneg = {k: {"virus_score": v["virus_score"]}
                        for k, v in byarm[NEGATIVE]["components"][comp].items()}
                cnegc = {k: v for k, v in cneg.items() if k in clean_names}
                cb = {}
                for parm in (POSITIVE_DSDNA, POSITIVE_RNA):
                    if parm not in byarm or parm not in cascade:
                        continue
                    npos = len(cascade[parm]["names"])
                    cpos = {k: {"virus_score": v["virus_score"]}
                            for k, v in byarm[parm]["components"][comp].items()}
                    pv = [v["virus_score"] for v in cpos.values()]
                    nv = [v["virus_score"] for v in cneg.values()]
                    cb[parm] = {
                        "asked": npos, "answered": len(cpos),
                        "auroc_as_labelled": round(auroc(pv, npos, nv, nneg), 4),
                        "auroc_clean_tier": round(auroc(
                            pv, npos, [v["virus_score"] for v in cnegc.values()], nclean), 4),
                        "auroc_bootstrap_as_labelled": auroc_ci(
                            pv, npos, nv, nneg, draws=args.bootstrap, rng=rng),
                        "at_1pct": operating_point(cpos, npos, cneg, nneg, "virus_score",
                                                   below=0.01,
                                                   extra={"clean_tier": (cnegc, nclean)}),
                        "at_0.6pct": operating_point(cpos, npos, cneg, nneg, "virus_score",
                                                     below=0.006,
                                                     extra={"clean_tier": (cnegc, nclean)}),
                        "roc": roc(cpos, npos, cneg, nneg, "virus_score"),
                    }
                armT["tools"][f"{tool}__{comp}_component_only"] = {
                    "note": "one of geNomad's two component scores, read from its own "
                            "intermediate table. NOT a tool anyone ships; it is the "
                            "ablation of its decision rule SPEC 12.13 says cannot be done "
                            "from outside.",
                    "answered_negative": len(cneg), "asked_negative": nneg,
                    "by_positive_arm": cb}
    # the tools' OWN calls, at their own presets, which is the published point
    calls_dir = args.rivals.parent
    armT["own_calls_at_their_own_preset"] = {}
    for tool, byarm in tools.items():
        if not tool.startswith("genomad"):
            continue
        for a, d in (gm if tool.endswith("full_markers") else gm_red).items():
            summary = [p for p in d.rglob("*_virus_summary.tsv")]
            if len(summary) != 1:
                raise Disagrees(f"{d}: expected one virus summary, found {len(summary)}")
            n = sum(1 for i, _ in enumerate(summary[0].open()) if i)
            asked = len(cascade[a]["names"]) if a in cascade else None
            armT["own_calls_at_their_own_preset"][f"{tool}/{a}"] = {
                "called": n, "asked": asked,
                "rate": round(n / asked, 6) if asked else None,
                "answered": len(byarm[a]["scored"])}
    for a, d in vs.items():
        t, _ = vs2_table(d)
        called = sum(1 for v in t.values() if v >= 0.5)
        asked = len(cascade[a]["names"]) if a in cascade else None
        # TWO counts, because the published number is the first and this run's curve uses
        # the second, and they differ. `opensource_bench_report.PARSERS["virsorter2"]`
        # counts a ROW in final-viral-score.tsv; the score column in a few of those rows is
        # below the --min-score the run was given, because the table also carries provirus
        # rows. "A tool's calls need not be a subset of its scored census" is already
        # recorded as a trap for this tool; both are reported rather than reconciled.
        armT["own_calls_at_their_own_preset"][f"virsorter2/{a}"] = {
            "called": len(t), "called_by_the_row_rule_the_published_rate_uses": len(t),
            "called_at_max_score_>=0.5": called, "asked": asked,
            "rate": round(len(t) / asked, 6) if asked else None,
            "rate_at_max_score_>=0.5": round(called / asked, 6) if asked else None,
            "answered": len(t)}
    if vs_nan:
        armT["virsorter2_nan_census"] = vs_nan
    man["arm_T_the_comparator_plane"] = armT

    # ---- arm O: the oracle ceiling over geNomad's own per-gene marker classes ----------
    if "genomad_full_markers" in tools and args.genomad_marker_metadata:
        meta = marker_metadata(args.genomad_marker_metadata)
        g = tools["genomad_full_markers"]
        for a in g:
            g[a]["genes"] = {k: with_marker_scores(v, meta)
                             for k, v in g[a]["genes"].items()}
        armO = {"what_it_is": "arm G's declared aggregation grid with geNomad's OWN per-gene "
                              "marker classes in place of a Pfam-name proxy: an upper bound "
                              "on any per-gene plasmid-evidence rule, declared unshippable "
                              "because it makes hapax's specificity a function of the tool "
                              "it is benchmarked against.",
                "by_rule": {}}
        gene_census = {}
        for a in (NEGATIVE, POSITIVE_DSDNA):
            if a not in g or a not in cascade:
                continue
            got = sum(1 for n in cascade[a]["rows"]
                      if any(x["resolved"] for x in g[a]["genes"].get(n, [])))
            genes_total = sum(len(g[a]["genes"].get(n, [])) for n in cascade[a]["rows"])
            genes_res = sum(1 for n in cascade[a]["rows"]
                            for x in g[a]["genes"].get(n, []) if x["resolved"])
            gene_census[a] = {"calls": len(cascade[a]["rows"]),
                              "calls_with_a_RESOLVED_marker_gene": got,
                              "genes_on_those_calls": genes_total,
                              "genes_whose_marker_resolved": genes_res,
                              "sequences_with_genes": len(g[a]["genes"]),
                              "marker_classes": dict(collections.Counter(
                                  x["klass"] for n in cascade[a]["rows"]
                                  for x in g[a]["genes"].get(n, [])))}
        armO["positive_census_C4"] = gene_census
        if any(v["calls_with_a_RESOLVED_marker_gene"] == 0 for v in gene_census.values()):
            raise Disagrees(
                "arm O resolved no marker on any call of an arm. The gene table carries no "
                "per-class score of its own, so an unresolved marker scores zero and the "
                "whole grid would refuse nothing while reading as a clean measurement.")
        for excl in (False, True):
            for rule in AGG_RULES:
                key = f"{rule}{'_excluding_the_called_gene' if excl else ''}"
                row = {}
                # The whole-genome arm is in this loop and not only the fragment arms,
                # because results/plasmid_calls/ killed the dominance rule exactly here:
                # it had been withheld as free on a fragment-only positive set and deletes
                # 227 of 911 whole genomes. A prophage-shaped rule is invisible at 1,500 nt.
                for a in (NEGATIVE, POSITIVE_DSDNA, POSITIVE_RNA, POSITIVE_WHOLE):
                    if a not in g or a not in cascade:
                        continue
                    removed = []
                    for n, r in cascade[a]["rows"].items():
                        verdict = aggregation_grid(
                            g[a]["genes"].get(n, []),
                            called_span=(r["qs"], r["qe"]), exclude_called_gene=excl)
                        if verdict[rule]:
                            removed.append(n)
                    kept = len(cascade[a]["rows"]) - len(removed)
                    asked = len(cascade[a]["names"])
                    row[a] = {"removed": len(removed), "called_after": kept,
                              "rate_after": round(kept / asked, 6),
                              "removed_clean_tier": sum(1 for n in removed
                                                        if n in clean_names),
                              "clean_rate_after": round(
                                  (len(neg_clean) - sum(1 for n in removed
                                                        if n in clean_names)) / nclean, 6)
                              if a == NEGATIVE else None,
                              "removed_names": sorted(removed)[:40]}
                armO["by_rule"][key] = row
        man["arm_O_the_oracle_ceiling"] = armO

    # ---- arm S: the supervised classifier on grouped splits ---------------------------
    if POSITIVE_DSDNA in cascade:
        defl = pc.deflines(args.viral_faa,
                           {r["subject"] for a in (NEGATIVE, POSITIVE_DSDNA)
                            for r in cascade[a]["rows"].values()})
        rows = []
        for a, y in ((POSITIVE_DSDNA, 1), (NEGATIVE, 0)):
            for n, r in cascade[a]["rows"].items():
                f = features(r, product=defl.get(r["subject"], ""),
                             has_rival="rival_bits" in r)
                rows.append({"name": n, "group": group_of(n), "y": y, "f": f, "arm": a})
        keys_all = sorted(rows[0]["f"])
        armS = {"n": len(rows), "positives": sum(r["y"] for r in rows), "passes": {}}
        for label, keys in (("all_features", keys_all),
                            ("no_name_derived_features",
                             [k for k in keys_all if k not in NAME_DERIVED])):
            for r in rows:
                r["x"] = [r["f"][k] for k in keys]
            cv = grouped_cv(rows, keys, folds=args.folds, rng=random.Random(args.seed),
                            iters=args.iters, lr=args.lr, l2=args.l2)
            pos = {r["name"]: {"p": cv["oof"][r["name"]]}
                   for r in rows if r["y"] == 1 and r["name"] in cv["oof"]}
            negs = {r["name"]: {"p": cv["oof"][r["name"]]}
                    for r in rows if r["y"] == 0 and r["name"] in cv["oof"]}
            npos = len(cascade[POSITIVE_DSDNA]["names"])
            negc = {k: v for k, v in negs.items() if k in clean_names}
            pv = [v["p"] for v in pos.values()]
            nv = [v["p"] for v in negs.values()]
            armS["passes"][label] = {
                "features": keys,
                "per_fold_degeneracy_census_K4": cv["per_fold"],
                "auroc_as_labelled": round(auroc(pv, npos, nv, nneg), 4),
                "auroc_clean_tier": round(
                    auroc(pv, npos, [v["p"] for v in negc.values()], nclean), 4),
                "auroc_bootstrap_as_labelled": auroc_ci(pv, npos, nv, nneg,
                                                        draws=args.bootstrap, rng=rng),
                "at_1pct": operating_point(pos, npos, negs, nneg, "p", below=0.01,
                                           extra={"clean_tier": (negc, nclean)}),
                "at_0.6pct": operating_point(pos, npos, negs, nneg, "p", below=0.006,
                                             extra={"clean_tier": (negc, nclean)}),
                "n_scored": {"positive": len(pos), "negative": len(negs)},
            }
        man["arm_S_the_supervised_classifier"] = armS

    # ---- C5: the fixed-total random null, imported, for every arm that removes ---------
    import mobile_gene_gate as mgg
    man["C5_fixed_total_random_null"] = {
        "what_it_is": "pool both arms' calls, remove the same TOTAL at random, count how "
                      "many land on the positive arm (results/mobile_gene_gate/, imported)",
        "by_arm": {}}
    if POSITIVE_DSDNA in cascade and "arm_O_the_oracle_ceiling" in man:
        for key, row in man["arm_O_the_oracle_ceiling"]["by_rule"].items():
            if NEGATIVE not in row or POSITIVE_DSDNA not in row:
                continue
            man["C5_fixed_total_random_null"]["by_arm"][key] = mgg.random_gate(
                negative=len(cascade[NEGATIVE]["rows"]),
                positive=len(cascade[POSITIVE_DSDNA]["rows"]),
                removed_neg=row[NEGATIVE]["removed"],
                removed_pos=row[POSITIVE_DSDNA]["removed"],
                rng=random.Random(args.seed), draws=args.bootstrap)

    # ---- the price of each operating point where this project operates ----------------
    # results/rna_margin/ already walked the bare best-hit rule up a bitscore grid against
    # the 152-genome divergent panel of results/distant_range/. That grid is the only
    # committed statement of what a score floor costs on the population this tool exists
    # for, and reading it here is what keeps the plasmid number from being quoted without
    # it. IT IS AN UPPER BOUND on what the floor costs the CASCADE, not the cascade's own
    # retention: the cascade is strictly stricter than the bare rule, so a bare-rule
    # retention at threshold X is at least the cascade-plus-X retention. The bound runs in
    # the conservative direction for any argument that the floor is expensive.
    if args.divergence_grid:
        grid = json.loads(args.divergence_grid.read_text())["matched_specificity"]["best_grid"]
        def interp(bits: float) -> dict:
            lo = max((g for g in grid if g["bitscore"] <= bits),
                     key=lambda g: g["bitscore"], default=None)
            hi = min((g for g in grid if g["bitscore"] >= bits),
                     key=lambda g: g["bitscore"], default=None)
            if lo is None or hi is None:
                return {"out_of_the_grid": bits,
                        "grid_spans": [grid[0]["bitscore"], grid[-1]["bitscore"]]}
            if lo["bitscore"] == hi["bitscore"]:
                f = 0.0
            else:
                f = (bits - lo["bitscore"]) / (hi["bitscore"] - lo["bitscore"])
            out = {"bitscore": bits, "between": [lo["bitscore"], hi["bitscore"]]}
            for k in ("all", "DNA", "RNA"):
                a, b = lo[k]["retention_percent"], hi[k]["retention_percent"]
                out[f"panel_retention_{k}_percent"] = round(a + f * (b - a), 1)
            out["background_percent"] = round(
                lo["background_percent"] + f * (hi["background_percent"]
                                                - lo["background_percent"]), 2)
            return out
        price = {"source": {"path": str(provenance.rel(args.divergence_grid)),
                            "sha256": provenance._sha(args.divergence_grid)},
                 "what_it_is": "the committed bitscore grid of results/rna_margin/ over the "
                               "152-genome divergent panel, read at the bitscore each "
                               "operating point implies. An UPPER BOUND on the cascade's "
                               "retention under the same floor, not the cascade's own.",
                 "the_shipped_cascade_for_comparison":
                     "142 of 160 (88.8%) at 0.50% of the real background arm, "
                     "results/distant_range/cascade.json",
                 "by_operating_point": {}}
        Rb = man["arm_R_the_reference_curve"]["by_positive_arm"].get(POSITIVE_DSDNA, {})
        for pt in ("at_1pct", "at_0.6pct"):
            o = Rb.get("by_score", {}).get("R1_bits", {}).get(pt)
            if o:
                price["by_operating_point"][f"R1_bits_{pt}"] = interp(o["threshold"])
        man["the_price_at_distance"] = price

    man["provenance"] = provenance.provenance(__file__)
    (args.out / f"plasmid_below_one_s{args.seed}.json").write_text(
        json.dumps(man, indent=1, default=str))
    print(json.dumps({"wrote": str(args.out / f"plasmid_below_one_s{args.seed}.json"),
                      "arms": {a: man["arms"][a]["after_the_gate"] for a in man["arms"]}}))


if __name__ == "__main__":
    main()
