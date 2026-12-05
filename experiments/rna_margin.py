"""WHY hapax retains RNA viruses the published tools miss, and where that stops.

READ `experiments/rna_margin.json` FIRST. It declares the two candidate causes, the two
orthogonal manipulations, four predictions and the kill condition, and it says which part of
this was exploratory and which was declared before it ran. `results/distant_range/` measured
THAT the margin is an RNA margin; this asks what produces it.

THE TWO CAUSES, AND WHY ONE EXPERIMENT CANNOT SEPARATE THEM BY ARGUMENT. hapax calls a
contig from the single best protein alignment over it. geNomad and VirSorter2 decide from a
statistic AGGREGATED OVER A GENOME'S GENES. Either the rule or the index could explain the
split, and the two manipulations below move one while holding the other:

  * `strata` holds the RULE fixed and changes the INDEX, using geNomad's own
    `--use-minimal-db` against its full marker set - 42,098 profiles against 227,897, a 5.4x
    change with geNomad's decision untouched. Read from committed files; no tool is re-run.
  * `rule` holds the INDEX fixed and changes the RULE, recomputing hapax's own calls from
    ONE `blastx --max-target-seqs 0` table under three decisions against the same stripped
    index.

WHY THE RULE ARM NEEDS ITS OWN SEARCH. hapax's production searcher runs
`blastx --max-target-seqs 1` (`classify_contigs.py`), so its output keeps one subject per
query and CANNOT be asked how many independent homologies a contig had. That is not an
oversight to work around - it is the single-hit rule showing up in the plumbing - but it
means a rule comparison has to come from a `--max-target-seqs 0` table. The control for
that is P4: the BEST rule computed here must reproduce `results/distant_range/`'s committed
id35 call set genome by genome, or no ablation number is reported. The search commands
behind that run are not committed, so this arm is also the reproduction that establishes
the baseline.

WHAT `proteins_with_a_relative` IS AND IS NOT. The stratifier bins genomes by how many of
their annotated proteins still have a findable relative after a tier's removal, read from
`results/distant_range/axis.json`. That is the BLASTP route's count, and hapax calls from
the blastx, which reaches 2,738 subjects the blastp never sees. So it is the QUERY's
homology breadth, not hapax's evidence breadth; the latter is measured directly in `rule`
and reported beside it. Binning by a proxy and calling it the thing is how the tier in
`results/distant_range/` leaked 45% of its deepest cell.
"""
from __future__ import annotations

import argparse
import collections
import json
import math
import statistics
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))

import false_call_cut
import provenance
import search_hits
from distant_range import BINS, OPERATING_BITSCORE, bin_of as band_of, hapax_calls, tier_filters

ROOT = Path(__file__).resolve().parents[1]
DECLARATION = Path(__file__).resolve().parent / "rna_margin.json"
PANEL = Path(__file__).resolve().parent / "distant_panel.json"
DISTANT = ROOT / "results/distant_range"

#: The band this experiment is about: the two bins of `results/distant_range/` that hold
#: real genomes at the project's operating point. Declared there, not re-chosen here.
BAND = ("[20,30)", "[30,35)")

#: The tier whose realised identities label the band. `results/distant_range/report.json`
#: uses id35 for the same reason and records it in `band_tier_used_for_the_label`.
BAND_TIER = "id35"

#: Gene-count bins. Round numbers chosen to put the single-ORF genomes in a bin of their
#: own, because that is the cell the mechanism is about; the others are decade-ish and
#: nothing here depends on their edges - the report prints the per-genome table too.
GENE_BINS = ((1, 1, "1"), (2, 4, "2-4"), (5, 19, "5-19"), (20, 10 ** 9, "20+"))


def sha256_of(path: Path) -> str:
    import hashlib
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def declared() -> dict:
    return json.loads(DECLARATION.read_text())


def gene_bin(n: int) -> str:
    for lo, hi, label in GENE_BINS:
        if lo <= n <= hi:
            return label
    raise ValueError(n)


def breadth_bin(p: int | None) -> str:
    """How many independent homologies the query offers, binned.

    `None` - no protein with a surviving relative at all - bins with 1 rather than getting a
    bin of its own: the question is whether a rule needing TWO observations can fire, and
    zero and one answer it the same way. The count is kept per genome in the output so the
    distinction is not lost.
    """
    return "<=1" if (p or 0) <= 1 else "2-4" if (p or 0) <= 4 else ">=5"


def fisher_two_sided(a: int, b: int, c: int, d: int) -> float:
    """Fisher's exact test, two-sided, by summing tables no likelier than the observed one.

    Written out rather than imported because scipy is not in `requirements.txt` and adding a
    dependency for one p-value on a 2x2 is a provenance change for the whole repo. Checked
    against the textbook tea-tasting table (1,9,11,3 -> 0.0027) in
    `tests/test_rna_margin.py`.

    A p-value is reported here for one reason: three of these tables have 7 genomes in a
    cell, and a stratified comparison on counts that small can be read as a null result when
    it is an unpowered one. The test says which. It is not a significance filter - every
    cell is printed whatever it reads.
    """
    def logp(w: int, x: int, y: int, z: int) -> float:
        lg = math.lgamma
        return (lg(w + x + 1) + lg(y + z + 1) + lg(w + y + 1) + lg(x + z + 1)
                - lg(w + 1) - lg(x + 1) - lg(y + 1) - lg(z + 1) - lg(w + x + y + z + 1))
    observed = logp(a, b, c, d)
    total = 0.0
    for i in range(0, min(a + b, a + c) + 1):
        j, k, l = a + b - i, a + c - i, d - (a - i)
        if j < 0 or k < 0 or l < 0:
            continue
        p = logp(i, j, k, l)
        if p <= observed + 1e-9:
            total += math.exp(p)
    return min(1.0, total)


# --------------------------------------------------------------------- the strata arm

def panel_rows() -> list[dict]:
    return json.loads(PANEL.read_text())["panel"]


def committed_calls(report: dict) -> dict[str, dict[str, int]]:
    """Per-genome 1/0 calls for every tool the committed report can be read at that level.

    REFUSES THE TOOLS WHOSE LISTS ARE TRUNCATED. `report.json` caps each cell's `missed`
    list at 20 accessions, which is invisible unless `asked - called` is compared against
    the list's length. Jaeger at both settings and VirSorter2's default two groups each miss
    more than 20 in a cell, so their per-genome calls are NOT recoverable from the committed
    file and they are left out of every stratified table here with that reason recorded -
    rather than silently analysed from a list that is missing its tail. Their aggregate
    numbers stand and are quoted from `results/distant_range/` where they belong.
    """
    out: dict[str, dict[str, int]] = {}
    refused: dict[str, str] = {}
    for tool, cells in report["competitors"].items():
        missed: set[str] = set()
        ok = True
        for cell in cells["all"].values():
            if cell["asked"] - cell["called"] != len(cell["missed"]):
                ok = False
            missed |= set(cell["missed"])
        if not ok:
            refused[tool] = ("its `missed` lists are truncated, so per-genome calls are not "
                             "recoverable from the committed report")
            continue
        out[tool] = missed
    for arm, label in (("no_gate_classify_contigs", "hapax_tier"),
                       ("evalue_1e-5_region_contest", "hapax_cascade")):
        missed = set()
        for cell in report["hapax"][arm][BAND_TIER]["all"].values():
            if cell["asked"] - cell["called"] != len(cell["missed"]):
                raise SystemExit(
                    f"hapax arm {arm} has a truncated missed list at {BAND_TIER}; the "
                    f"baseline of this experiment cannot be read from the committed report")
            missed |= set(cell["missed"])
        out[f"{label}_{BAND_TIER}"] = missed
    return out, refused


def cmd_strata(args: argparse.Namespace) -> None:
    report = json.loads((DISTANT / "report.json").read_text())
    axis = json.loads((DISTANT / "axis.json").read_text())
    missed_by, refused = committed_calls(report)
    tools = sorted(missed_by)

    rows = []
    for r in panel_rows():
        acc = r["versioned_accession"]
        ident = axis[BAND_TIER].get(acc, {}).get("identity")
        rows.append({
            "accession": acc, "family": r["family"], "kind": r["kind"],
            "length": r["length"], "genes": r["n_proteins"],
            "realised_identity": ident, "band": band_of(ident),
            "proteins_with_a_relative":
                axis[BAND_TIER].get(acc, {}).get("proteins_with_a_relative"),
            "called": {t: int(acc not in missed_by[t]) for t in tools},
        })
    band = [r for r in rows if r["band"] in BAND]

    def table(key, binner):
        out = {}
        for r in band:
            cell = out.setdefault(binner(r), {"n": 0, "called": {t: 0 for t in tools},
                                              "DNA": 0, "RNA": 0})
            cell["n"] += 1
            cell[r["kind"]] += 1
            for t in tools:
                cell["called"][t] += r["called"][t]
        return out

    by_genes = table("genes", lambda r: gene_bin(r["genes"]))
    by_breadth = table("breadth", lambda r: breadth_bin(r["proteins_with_a_relative"]))
    by_genes_kind = table("genes_kind", lambda r: f'{gene_bin(r["genes"])}/{r["kind"]}')
    by_breadth_kind = table("b_kind",
                            lambda r: f'{breadth_bin(r["proteins_with_a_relative"])}/{r["kind"]}')
    cross = table("gene_x_len",
                  lambda r: ("1 gene" if r["genes"] == 1 else ">1 gene")
                            + ("/<3kb" if r["length"] < 3000 else "/>=3kb"))

    # The type effect, raw and within homology-breadth strata. The point of the test is the
    # CONTRAST between those two lines, so both are computed the same way from the same rows.
    effects = {}
    for t in tools:
        def two_by_two(sel):
            dna = [r for r in band if r["kind"] == "DNA" and sel(r)]
            rna = [r for r in band if r["kind"] == "RNA" and sel(r)]
            a = sum(r["called"][t] for r in dna); b = len(dna) - a
            c = sum(r["called"][t] for r in rna); d = len(rna) - c
            return {"DNA_called": a, "DNA_n": len(dna), "RNA_called": c, "RNA_n": len(rna),
                    "p": round(fisher_two_sided(a, b, c, d), 4) if dna and rna else None}
        effects[t] = {
            "type_effect_raw": two_by_two(lambda r: True),
            "type_effect_within_breadth": {
                g: two_by_two(lambda r, g=g: breadth_bin(r["proteins_with_a_relative"]) == g)
                for g in ("<=1", "2-4", ">=5")},
        }
        narrow = [r for r in band if breadth_bin(r["proteins_with_a_relative"]) == "<=1"]
        wide = [r for r in band if breadth_bin(r["proteins_with_a_relative"]) != "<=1"]
        a = sum(r["called"][t] for r in narrow); b = len(narrow) - a
        c = sum(r["called"][t] for r in wide); d = len(wide) - c
        effects[t]["breadth_effect"] = {
            "narrow_called": a, "narrow_n": len(narrow),
            "wide_called": c, "wide_n": len(wide),
            "p": round(fisher_two_sided(a, b, c, d), 4)}

    # Standardisation: each type's retention re-weighted to the other's gene-count mix. This
    # is the counterfactual "would geNomad still look worse on RNA if RNA genomes carried as
    # many genes as DNA ones", and it is reported with the strata it could not fill, because
    # no RNA genome in this panel has 20+ genes and a weight with no stratum behind it is a
    # number invented by the weighting.
    standardised = {}
    for t in tools:
        standardised[t] = {}
        for src, tgt in (("RNA", "DNA"), ("DNA", "RNA")):
            weights = collections.Counter(gene_bin(r["genes"]) for r in band
                                          if r["kind"] == tgt)
            num = den = 0.0
            absent = []
            for g, w in weights.items():
                s = [r for r in band if r["kind"] == src and gene_bin(r["genes"]) == g]
                if not s:
                    absent.append(g)
                    continue
                num += w * sum(r["called"][t] for r in s) / len(s)
                den += w
            raw = [r for r in band if r["kind"] == src]
            standardised[t][src] = {
                "raw_percent": round(100 * sum(r["called"][t] for r in raw) / len(raw), 1),
                "at_other_gene_mix_percent": round(100 * num / den, 1) if den else None,
                "strata_the_other_type_has_and_this_one_does_not": sorted(absent),
                "why_that_matters": "those weights are dropped and the denominator "
                                    "renormalised, so the counterfactual is over the strata "
                                    "both types populate, not over all four",
            }

    out = {
        "band": list(BAND), "band_tier": BAND_TIER, "n_in_band": len(band),
        "tools_refused_for_truncated_lists": refused,
        "genome_census": {
            k: {"n": sum(1 for r in band if r["kind"] == k),
                "median_genes": statistics.median([r["genes"] for r in band
                                                   if r["kind"] == k]),
                "median_length": statistics.median([r["length"] for r in band
                                                    if r["kind"] == k]),
                "fraction_with_at_most_one_relative_percent": round(
                    100 * sum(1 for r in band if r["kind"] == k
                              and (r["proteins_with_a_relative"] or 0) <= 1)
                    / sum(1 for r in band if r["kind"] == k), 1)}
            for k in ("DNA", "RNA")},
        "by_gene_count": by_genes, "by_gene_count_and_type": by_genes_kind,
        "by_homology_breadth": by_breadth, "by_homology_breadth_and_type": by_breadth_kind,
        "gene_count_crossed_with_length": cross,
        "type_and_breadth_effects": effects,
        "gene_mix_standardisation": standardised,
        "genomad_index_ablation": {
            "what_moved": "geNomad's marker set, 42,098 profiles against 227,897, with its "
                          "decision rule and every other flag held fixed",
            "by_homology_breadth": {
                g: {"n": sum(1 for r in band
                             if breadth_bin(r["proteins_with_a_relative"]) == g),
                    "minimal": sum(r["called"]["genomad_minimal"] for r in band
                                   if breadth_bin(r["proteins_with_a_relative"]) == g),
                    "full": sum(r["called"]["genomad_full"] for r in band
                                if breadth_bin(r["proteins_with_a_relative"]) == g),
                    "hapax_cascade": sum(r["called"][f"hapax_cascade_{BAND_TIER}"]
                                         for r in band
                                         if breadth_bin(r["proteins_with_a_relative"]) == g)}
                for g in ("<=1", "2-4", ">=5")},
        },
        "per_genome": sorted(band, key=lambda r: (r["kind"], r["genes"])),
        "this_arm_is_exploratory": declared()["what_was_exploratory_and_what_was_declared"],
    }
    args.out.mkdir(parents=True, exist_ok=True)
    (args.out / "strata.json").write_text(json.dumps(out, indent=2) + "\n")
    (args.out / "strata_manifest.json").write_text(json.dumps({
        "script": "experiments/rna_margin.py strata",
        **provenance.provenance(__file__),
        "seed": args.seed,
        "declaration_sha256": sha256_of(DECLARATION),
        "panel_sha256": sha256_of(PANEL),
        "band": list(BAND), "band_tier": BAND_TIER,
        "inputs": ["results/distant_range/report.json",
                   "results/distant_range/axis.json",
                   "experiments/distant_panel.json"],
        "no_tool_was_re_run": "every number in this arm is a re-reading of committed files",
    }, indent=2) + "\n")
    print(json.dumps({k: v for k, v in out.items() if k != "per_genome"}, indent=2)[:4000])


# ----------------------------------------------------------------------- the rule arm

def surviving_rows(genome_hits: Path, removed: set[str], bitscore: float,
                   evalue_below: float | None) -> dict[str, list[dict]]:
    """Every surviving HSP at or above the operating bitscore, per query.

    One pass, one filter order, shared by all three rules - so the three differ in their
    DECISION and in nothing else. Computing each rule from its own pass is how a rule
    comparison turns into a comparison of two filters.
    """
    keep: dict[str, list[dict]] = collections.defaultdict(list)
    for row in search_hits.read_hits(genome_hits, program="diamond_blastx"):
        if row["sseqid"] in removed:
            continue
        if evalue_below is not None and not search_hits.passes_floor(
                row, evalue_below=evalue_below):
            continue
        if row["bitscore"] < bitscore:
            continue
        keep[row["qseqid"]].append(row)
    return keep


def distinct_regions(rows: list[dict]) -> int:
    """How many non-overlapping query regions carry a surviving hit.

    `false_call_cut._non_overlapping`, IMPORTED, not a local rule. The first version of this
    function was a greedy maximum-independent-set over interval ends, which is a different
    rule and a looser one: on three HSPs at [1,100], [50,150] and [120,200] it returns 2
    where the shared rule returns 1, because the shared rule is greedy BEST-FIRST by bitscore
    and the highest-scoring HSP in the middle blocks both flanks. Maximising the count of
    non-overlapping intervals makes a two-region requirement as easy to satisfy as possible,
    so the retention cost it measures is a FLOOR on what this repo's own region rule costs.
    `results/false_call_cut/` and `experiments/survivor_census.py` both count a contig's
    regions with the shared rule, and a second spelling of "a second region" in a report
    about what a second region is worth is exactly the duplication CLAUDE.md's shared-module
    convention exists to prevent. Caught by the thread that measured `results/dna_gap/`.

    Coordinates are normalised to min/max here because a blastx HSP on the reverse strand
    reports qstart > qend, and `region_contest._overlap` assumes qs <= qe - the same
    normalisation `region_contest.read_hsps` does at line 97. Without it a reverse-strand
    span reads as negative length and overlaps nothing, so every minus-strand hit would
    count as its own region: the direction that would INFLATE this experiment's ablation.
    """
    hsps = [{"qs": min(r["qstart"], r["qend"]), "qe": max(r["qstart"], r["qend"]),
             "bits": r["bitscore"]} for r in rows]
    return len(false_call_cut._non_overlapping(hsps))


def rule_calls(keep: dict[str, list[dict]]) -> dict[str, dict]:
    """The three decisions, per query, from one surviving-HSP table."""
    out = {}
    for q, rows in keep.items():
        subjects = {r["sseqid"] for r in rows}
        out[q] = {
            "best_bitscore": max(r["bitscore"] for r in rows),
            "distinct_subjects": len(subjects),
            "distinct_regions": distinct_regions(rows),
            "BEST": True,
            "TWO_SUBJECTS": len(subjects) >= 2,
            "TWO_REGIONS": distinct_regions(rows) >= 2,
        }
    return out


def arm_rates(keep: dict[str, list[dict]], asked: list[str]) -> dict:
    """Each rule's call rate over a named membership list.

    `asked` is the arm's own membership, not the keys of the hit table: a background contig
    with no HSP at all never appears in the table, and a rate over the table's keys is a rate
    over the contigs that had a hit - which is the hit-only denominator this repo has already
    had to withdraw a number over.
    """
    calls = rule_calls(keep)
    out = {"asked": len(asked)}
    for rule in ("BEST", "TWO_SUBJECTS", "TWO_REGIONS"):
        called = sum(1 for a in asked if calls.get(a, {}).get(rule))
        out[rule] = {"called": called,
                     "rate_percent": round(100 * called / len(asked), 3) if asked else None}
    return out


def members(path: Path) -> list[str]:
    return [l.split()[0] for l in path.read_text().splitlines() if l.strip()]


def fasta_names(path: Path) -> list[str]:
    return [l[1:].split()[0] for l in path.read_text().splitlines() if l.startswith(">")]


def cmd_rule(args: argparse.Namespace) -> None:
    report = json.loads((DISTANT / "report.json").read_text())
    axis = json.loads((DISTANT / "axis.json").read_text())
    rows = panel_rows()
    by_acc = {r["versioned_accession"]: r for r in rows}
    filters = tier_filters(args.panel_hits, args.genome_hits)
    removed = filters[args.tier]

    # P4, the control, FIRST: if BEST does not reproduce the committed call set there is no
    # baseline to ablate against and nothing below is reported.
    baseline = hapax_calls(args.genome_hits, removed, {}, None, OPERATING_BITSCORE, None)
    committed_missed = set()
    for cell in report["hapax"]["no_gate_classify_contigs"][args.tier]["all"].values():
        committed_missed |= set(cell["missed"])
    committed = {a for a in by_acc if a not in committed_missed}
    here = set(baseline)
    control = {"tier": args.tier,
               "committed_calls": len(committed), "this_run_calls": len(here),
               "only_committed": sorted(committed - here),
               "only_this_run": sorted(here - committed),
               "agree": committed == here,
               "why_this_gate": "the no-gate arm, because classify_contigs.py applies none "
                                "and that is the shipped classifier"}
    if not control["agree"] and not args.report_anyway:
        raise SystemExit(
            "P4 FAILED: the BEST rule computed here does not reproduce "
            f"results/distant_range/'s committed {args.tier} call set "
            f"({len(here)} against {len(committed)}; only committed "
            f"{control['only_committed'][:8]}, only here {control['only_this_run'][:8]}). "
            "The search commands behind that run are not committed, so this is a search "
            "difference, not a rule difference, and no rule number is reported. Re-run with "
            "--report-anyway only to write the control out for inspection.")

    keep = surviving_rows(args.genome_hits, removed, OPERATING_BITSCORE, None)
    calls = rule_calls(keep)

    band = [r for r in rows
            if band_of(axis[args.tier].get(r["versioned_accession"], {}).get("identity"))
            in BAND]
    def cell(sel):
        s = [r for r in band if sel(r)]
        got = {}
        for rule in ("BEST", "TWO_SUBJECTS", "TWO_REGIONS"):
            k = sum(1 for r in s
                    if calls.get(r["versioned_accession"], {}).get(rule))
            got[rule] = {"called": k, "n": len(s),
                         "retention_percent": round(100 * k / len(s), 1) if s else None}
        return got

    # The whole panel as well as the band, because the shipped cascade's own numbers in
    # `results/distant_range/cascade.json` are over all 160 and its per-genome calls after
    # the subject witness are a COUNT in that file, not a list - so a comparison against the
    # cascade can only be made at this denominator. Reporting the band cell against the
    # cascade's 160-genome cell would compare two different question sets.
    def cell_over(rowset):
        got = {}
        for rule in ("BEST", "TWO_SUBJECTS", "TWO_REGIONS"):
            k = sum(1 for r in rowset
                    if calls.get(r["versioned_accession"], {}).get(rule))
            got[rule] = {"called": k, "n": len(rowset),
                         "retention_percent": round(100 * k / len(rowset), 1)
                         if rowset else None}
        return got

    panel_arm = {
        "all_160_the_cascade_denominator": cell_over(rows),
        "all": cell(lambda r: True),
        "DNA": cell(lambda r: r["kind"] == "DNA"),
        "RNA": cell(lambda r: r["kind"] == "RNA"),
        "by_gene_count": {g: cell(lambda r, g=g: gene_bin(r["n_proteins"]) == g)
                          for _, _, g in GENE_BINS},
        "by_homology_breadth": {
            g: cell(lambda r, g=g: breadth_bin(
                axis[args.tier].get(r["versioned_accession"], {})
                .get("proteins_with_a_relative")) == g)
            for g in ("<=1", "2-4", ">=5")},
    }

    lost = [r["versioned_accession"] for r in band
            if calls.get(r["versioned_accession"], {}).get("BEST")
            and not calls.get(r["versioned_accession"], {}).get("TWO_SUBJECTS")]
    lost_detail = [{
        "accession": a, "kind": by_acc[a]["kind"], "genes": by_acc[a]["n_proteins"],
        "length": by_acc[a]["length"], "family": by_acc[a]["family"],
        "proteins_with_a_relative":
            axis[args.tier].get(a, {}).get("proteins_with_a_relative"),
        "distinct_surviving_subjects": calls[a]["distinct_subjects"],
        "distinct_surviving_regions": calls[a]["distinct_regions"],
    } for a in lost]

    # The evidence breadth hapax's OWN route sees, which is the thing the proxy stands in
    # for. Reported per type so the proxy can be checked rather than trusted.
    evidence = {}
    for kind in ("DNA", "RNA"):
        subs = [calls.get(r["versioned_accession"], {}).get("distinct_subjects", 0)
                for r in band if r["kind"] == kind]
        regs = [calls.get(r["versioned_accession"], {}).get("distinct_regions", 0)
                for r in band if r["kind"] == kind]
        evidence[kind] = {
            "n": len(subs),
            "median_distinct_subjects": statistics.median(subs) if subs else None,
            "genomes_with_one_subject": sum(1 for x in subs if x == 1),
            "median_distinct_regions": statistics.median(regs) if regs else None,
            "genomes_with_one_region": sum(1 for x in regs if x == 1),
        }

    negatives = {}
    for name, hits, asked in (
            ("background_taxonomic", args.background_hits, members(args.background_members)),
            ("background_taxonomic_at_least_1500nt", args.background_long_hits,
             members(args.background_long_members))):
        negatives[name] = arm_rates(
            surviving_rows(hits, removed, OPERATING_BITSCORE, None), asked)
    nulls = {}
    for i, (hits, fa) in enumerate(zip(args.null_hits, args.null_fasta), start=1):
        nulls[f"s{i}"] = arm_rates(
            surviving_rows(hits, removed, OPERATING_BITSCORE, None), fasta_names(fa))

    # MATCHED SPECIFICITY, because a rule that costs retention is not thereby a worse rule.
    # TWO_REGIONS reads a much lower false-call rate than BEST, and a reader is entitled to
    # ask whether its lost sensitivity is just what any stricter setting costs. So BEST is
    # also walked up a bitscore grid and read at the setting where its background rate
    # MATCHES TWO_REGIONS'. If BEST at matched background retains more, the single-hit rule
    # is not merely a looser threshold; if it retains less, the region rule is the better
    # instrument and this experiment says so.
    bg_asked = members(args.background_members)
    grid = []
    for bs in (50, 60, 70, 80, 90, 100, 120, 150, 200, 300, 500):
        pk = surviving_rows(args.genome_hits, removed, float(bs), None)
        bk = surviving_rows(args.background_hits, removed, float(bs), None)
        bcalls = rule_calls(bk)
        called_bg = sum(1 for a in bg_asked if bcalls.get(a, {}).get("BEST"))
        pcalls = rule_calls(pk)
        def ret(sel):
            s2 = [r for r in band if sel(r)]
            k = sum(1 for r in s2 if pcalls.get(r["versioned_accession"], {}).get("BEST"))
            return {"called": k, "n": len(s2),
                    "retention_percent": round(100 * k / len(s2), 1) if s2 else None}
        grid.append({"rule": "BEST", "bitscore": bs,
                     "background_percent": round(100 * called_bg / len(bg_asked), 3),
                     "all": ret(lambda r: True), "DNA": ret(lambda r: r["kind"] == "DNA"),
                     "RNA": ret(lambda r: r["kind"] == "RNA")})

    out = {
        "control_P4": control,
        "matched_specificity": {
            "what_it_answers": "whether TWO_REGIONS' lost retention is just what any "
                               "stricter setting costs. BEST is walked up a bitscore grid "
                               "and read where its real-background rate matches "
                               "TWO_REGIONS'; the comparison is then at one operating point "
                               "on the negative arm rather than at one threshold.",
            "two_regions_background_percent":
                negatives["background_taxonomic"]["TWO_REGIONS"]["rate_percent"],
            "best_grid": grid,
        },
        "operating_point": {"bitscore": OPERATING_BITSCORE, "significance_gate": None,
                            "tier": args.tier,
                            "index_proteins_removed": len(removed),
                            "search": "DIAMOND blastx --sensitive --evalue 10 "
                                      "--max-target-seqs 0, against the same RefSeq viral "
                                      "index; --max-target-seqs 0 and not production's 1 "
                                      "because the production table keeps one subject per "
                                      "query and cannot be asked how many there were"},
        "panel": panel_arm,
        "evidence_breadth_hapax_own_route": evidence,
        "genomes_TWO_SUBJECTS_loses": lost_detail,
        "negatives": negatives,
        "shuffled_nulls": nulls,
        "how_to_read_the_negatives": "A rule that lifts retention and its false-call rate "
                                     "together buys nothing, which is what this repo "
                                     "measured for geNomad --relaxed and VirSorter2's open "
                                     "settings. The single-hit rule has to be read as the "
                                     "pair.",
    }
    args.out.mkdir(parents=True, exist_ok=True)
    (args.out / "rule.json").write_text(json.dumps(out, indent=2) + "\n")
    (args.out / "rule_manifest.json").write_text(json.dumps({
        "script": "experiments/rna_margin.py rule",
        **provenance.provenance(__file__),
        "seed": args.seed,
        "declaration_sha256": sha256_of(DECLARATION),
        "panel_sha256": sha256_of(PANEL),
        "tier": args.tier, "bitscore": OPERATING_BITSCORE,
        "index": "RefSeq viral viral.1.protein.faa.gz, 722,823 proteins, sha256 "
                 "a26b0e9255493eb8843f88badbacfddbbfa8320fb4a8b2e2b11af8ba5993de73",
        "inputs": {k: provenance.rel(v) for k, v in
                   (("panel_hits", args.panel_hits), ("genome_hits", args.genome_hits),
                    ("background_hits", args.background_hits),
                    ("background_long_hits", args.background_long_hits))},
    }, indent=2) + "\n")
    print(json.dumps({k: v for k, v in out.items()
                      if k not in ("genomes_TWO_SUBJECTS_loses",)}, indent=2)[:6000])


# ------------------------------------------------------------------- the type labels

#: The panel's `kind` is the GenBank LOCUS molecule word (`experiments/panel_genomes.json`
#: records that basis for the 12-genome panel and `distant_range_panel.py` uses the same
#: field). That word describes THE MOLECULE THAT WAS SEQUENCED, and an RNA virus deposited
#: as a cDNA clone carries `DNA`. So the type split of every DNA-vs-RNA number in this repo
#: is a submission convention, not a property of the virus, and this arm measures by how
#: much. ICTV placement is read from the record's own ORGANISM lineage.
#: Realm level, not kingdom level, and that choice was made by a result rather than by
#: taste. The first version of this rule tested for `Orthornavirae` and flagged
#: Tonesaviridae and Tomosaviridae - two satellite RNA families that ICTV places directly
#: under Riboviria with no kingdom below it - as "not RNA", which is wrong about the virus
#: and would have been published as two of six panel errors. Reading the realm and
#: subtracting the reverse-transcribing kingdom separates the molecule from the taxonomy
#: without needing a family list.
RNA_GENOME_TAXA = ("Riboviria", "Ribozyviria")
#: Reverse-transcribing lineages, which are the judgement calls and are NOT counted as
#: errors either way: Retroviridae has an RNA genome and a DNA stage, Caulimoviridae a DNA
#: genome and an RNA stage, and a one-word type label cannot be right about both. They are
#: listed in the output so a reader can decide rather than inherit this script's opinion.
AMBIGUOUS_TAXA = ("Pararnavirae",)


def parse_lineage(gbff: Path, wanted: set[str]) -> dict[str, dict]:
    """The LOCUS molecule word and the ORGANISM lineage for each wanted accession.

    Streams the release rather than using efetch: the panel was selected from this file and
    its sha256 is in `results/distant_range/panel_manifest.json`, so reading the labels from
    the same bytes makes this a statement about the panel and not about today's NCBI.
    """
    import gzip
    out: dict[str, dict] = {}
    acc = molecule = None
    lineage: list[str] = []
    in_lineage = False
    with gzip.open(gbff, "rt") as fh:
        for line in fh:
            if line.startswith("LOCUS"):
                parts = line.split()
                molecule = parts[4] if len(parts) > 4 else None
            elif line.startswith("VERSION"):
                acc = line.split()[1]
            elif line.startswith("  ORGANISM"):
                in_lineage, lineage = True, []
            elif in_lineage and line.startswith(" " * 12):
                lineage.append(line.strip())
            elif in_lineage:
                in_lineage = False
            if line.startswith("//"):
                if acc in wanted:
                    out[acc] = {"molecule_word": molecule,
                                "lineage": " ".join(lineage).rstrip(".")}
                acc, molecule, lineage = None, None, []
    missing = wanted - set(out)
    if missing:
        raise SystemExit(f"{len(missing)} panel accessions are not in {gbff} "
                         f"(e.g. {sorted(missing)[:5]}); this is not the release the panel "
                         f"was selected from and no label number from it is readable")
    return out


def retention_by_corrected_type(band_rows: list[dict], fix: dict[str, str]) -> dict:
    """Every tool's band retention under the panel's labels and under the corrected ones.

    WHY THIS IS HERE AND NOT LEFT AS PROSE. `results/distant_range/`'s headline is split by
    type, and four of the records in it are typed by a submission convention rather than by
    the virus. Saying so without recomputing the split would leave a reader to guess whether
    it matters. It moves hapax's RNA cell off 100.0%, which is the direction that costs this
    repo a round number, so it is computed rather than asserted.
    """
    report = json.loads((DISTANT / "report.json").read_text())
    missed_by, _ = committed_calls(report)
    out: dict[str, dict] = {}
    for tool, missed in missed_by.items():
        out[tool] = {}
        for label, keyed in (("as_committed", False), ("corrected", True)):
            cells = {}
            for kind in ("DNA", "RNA"):
                sel = [r for r in band_rows
                       if (fix.get(r["versioned_accession"], r["kind"]) if keyed
                           else r["kind"]) == kind]
                called = sum(1 for r in sel
                             if r["versioned_accession"] not in missed)
                cells[kind] = {"called": called, "n": len(sel),
                               "retention_percent": round(100 * called / len(sel), 1)
                               if sel else None}
            out[tool][label] = cells
    return out


def cmd_labels(args: argparse.Namespace) -> None:
    axis = json.loads((DISTANT / "axis.json").read_text())
    rows = panel_rows()
    wanted = {r["versioned_accession"] for r in rows}
    lineages = parse_lineage(args.gbff, wanted)
    disagree, ambiguous = [], []
    for r in rows:
        acc = r["versioned_accession"]
        lin = lineages[acc]["lineage"]
        entry = {
            "accession": acc, "family": r["family"], "label_in_panel": r["kind"],
            "locus_molecule_word": lineages[acc]["molecule_word"],
            "genes": r["n_proteins"], "length": r["length"],
            "realised_identity_at_band_tier":
                axis[BAND_TIER].get(acc, {}).get("identity"),
            "in_band": band_of(axis[BAND_TIER].get(acc, {}).get("identity")) in BAND,
            "lineage": lin,
        }
        if any(t in lin for t in AMBIGUOUS_TAXA):
            ambiguous.append(entry)
            continue
        if any(t in lin for t in RNA_GENOME_TAXA) != (r["kind"] == "RNA"):
            disagree.append(entry)
    band_rows = [r for r in rows
                 if band_of(axis[BAND_TIER].get(r["versioned_accession"], {})
                            .get("identity")) in BAND]
    out = {
        "what_this_measures": "how often the panel's DNA/RNA label, which is the GenBank "
                              "LOCUS molecule word, disagrees with the record's own ICTV "
                              "placement. The molecule word names what was sequenced, so an "
                              "RNA virus deposited as a cDNA clone reads DNA.",
        "rule": {"rna_genome_taxa": list(RNA_GENOME_TAXA),
                 "not_counted_either_way": list(AMBIGUOUS_TAXA),
                 "why": "a reverse-transcribing virus has both molecules and a one-word "
                        "label cannot be right about both; those records are listed, not "
                        "scored"},
        "panel_n": len(rows), "band_n": len(band_rows),
        "disagreements": disagree,
        "reverse_transcribing_not_scored": ambiguous,
        "retention_by_corrected_type": retention_by_corrected_type(
            band_rows, {e["accession"]: ("RNA" if e["label_in_panel"] == "DNA" else "DNA")
                        for e in disagree}),
        "single_gene_records_in_band": [
            {"accession": r["versioned_accession"], "label_in_panel": r["kind"],
             "family": r["family"],
             "rna_genome_by_lineage": any(
                 t in lineages[r["versioned_accession"]]["lineage"]
                 for t in RNA_GENOME_TAXA)}
            for r in band_rows if r["n_proteins"] == 1],
    }
    args.out.mkdir(parents=True, exist_ok=True)
    (args.out / "labels.json").write_text(json.dumps(out, indent=2) + "\n")
    (args.out / "labels_manifest.json").write_text(json.dumps({
        "script": "experiments/rna_margin.py labels",
        **provenance.provenance(__file__),
        "seed": args.seed,
        "declaration_sha256": sha256_of(DECLARATION),
        "panel_sha256": sha256_of(PANEL),
        "gbff": str(args.gbff),
        "gbff_sha256_recorded_by_the_panel_run":
            "c2a2f2cbc40add4a872c495ce1abdaa8f94f3db17a0cac5907aa8ea4bd4b5d57",
        "gbff_sha256_here": sha256_of(args.gbff),
    }, indent=2) + "\n")
    print(json.dumps({k: v for k, v in out.items() if k != "disagreements"}, indent=2))
    print(f"{len(disagree)} disagreements, {len(ambiguous)} reverse-transcribing not scored")


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    sub = ap.add_subparsers(dest="cmd", required=True)

    s = sub.add_parser("strata", help="where the margin sits, from committed files")
    s.add_argument("--out", type=Path, default=ROOT / "results/rna_margin")
    s.add_argument("--seed", type=int, default=1)
    s.set_defaults(fn=cmd_strata)

    r = sub.add_parser("rule", help="hapax's own decision rule, ablated")
    r.add_argument("--panel-hits", type=Path, required=True)
    r.add_argument("--genome-hits", type=Path, required=True)
    r.add_argument("--background-hits", type=Path, required=True)
    r.add_argument("--background-members", type=Path, required=True)
    r.add_argument("--background-long-hits", type=Path, required=True)
    r.add_argument("--background-long-members", type=Path, required=True)
    r.add_argument("--null-hits", type=Path, nargs="+", required=True)
    r.add_argument("--null-fasta", type=Path, nargs="+", required=True)
    r.add_argument("--tier", default="id35")
    r.add_argument("--report-anyway", action="store_true",
                   help="write the control out even when P4 fails; no rule number from such "
                        "a run is reportable")
    r.add_argument("--out", type=Path, default=ROOT / "results/rna_margin")
    r.add_argument("--seed", type=int, default=1)
    r.set_defaults(fn=cmd_rule)

    l = sub.add_parser("labels", help="the panel's DNA/RNA labels against ICTV placement")
    l.add_argument("--gbff", type=Path, required=True,
                   help="the RefSeq viral genomic release the panel was selected from")
    l.add_argument("--out", type=Path, default=ROOT / "results/rna_margin")
    l.add_argument("--seed", type=int, default=1)
    l.set_defaults(fn=cmd_labels)

    args = ap.parse_args()
    args.fn(args)


if __name__ == "__main__":
    main()
