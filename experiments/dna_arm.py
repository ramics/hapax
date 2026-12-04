#!/usr/bin/env python3
"""The DNA arm, and the red-team of the RNA margin. One run, because they are one measurement.

WHY THIS FILE EXISTS. `results/bench_matched/` found that hapax's margin over geNomad,
VirSorter2 and Jaeger is an RNA margin: at r20, its real operating point, hapax kept 100% of
both types while geNomad kept 93.3% of the DNA genomes and 35.6% of the RNA ones. Imo asked
two things about that on 2026-12-04 - look at DNA viruses, and "100% vs 36% feels like a huge
difference... not settings?" - and both are answered by the same arm run wider and fairer:

  * The DNA side of that split is THREE genomes. 93.3% is 14 of 15 rung sequences, and one
    genome moves it 6.7 points. `experiments/dna_panel.json` grows the panel to 20 DNA and
    20 RNA across 17 declared DNA families.
  * Every competitor was run below its own ceiling. geNomad ran with all seven of its
    post-classification filters ON (`--relaxed` was never passed) on its REDUCED marker set
    at default search sensitivity; Jaeger's two decision thresholds (`--rc`, `--pc`) were
    never moved, only its window; VirSorter2 ran at its default score. Each tool is run here
    at the published setting AND at its most sensitive documented one.
  * hapax's own held-out index removes the panel genomes and leaves their relatives in -
    which its docstring says plainly. The removal tiers here take the neighbourhood out too,
    at 90/70/50/30% identity, which is the only arm that can refuse the margin from hapax's
    side.

The declaration - settings, tiers, five predictions and the conditions under which the RNA
margin gets WITHDRAWN - is `experiments/dna_arm.json`, committed before anything here ran.
Its sha256 goes into every manifest this script writes.

THE RULE THAT MAKES A "MOST SENSITIVE" ROW READABLE. A tool at `--min-score 0` reaches 100%
retention by calling everything, so a retention number here is reported only beside its
shuffled null at the same setting and its false-call rate on real background at the same
setting. A setting that lifts retention and the null together bought nothing, and the table
says so rather than crediting it.

WHAT THIS SCRIPT DOES NOT TOUCH. The cascade, the region contest and the false-call rate: a
sibling thread owns those. Everything here is new files writing to `results/dna_arm/`.
"""
from __future__ import annotations

import argparse
import collections
import csv
import gzip
import json
import random
import subprocess
import sys
import time
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))

import provenance
import search_hits
from matched_specificity import (competitor_entry, genome_of, ladder_retention,
                                 realised_identity)
from opensource_bench import build_panel, read_fasta, write_fasta
from opensource_bench_report import PARSERS, ToolOutputMissing
from opensource_bench_protein_tier import OPERATING_BITSCORE, self_removed_fasta
from viral_call_arms import background_arms

ROOT = Path(__file__).resolve().parents[1]
DECLARATION = Path(__file__).resolve().parent / "dna_arm.json"
PANEL = Path(__file__).resolve().parent / "dna_panel.json"
PROD_CONTIGS = ROOT / "results/prod_SRR34217566/sample_contigs.fa.gz"
PROD_EVIDENCE = ROOT / "results/prod_SRR34217566/run_s1/removal_evidence.tsv"

#: The declared rungs and seeds. Read from the declaration rather than retyped, so a rung
#: cannot drift between the file that promised it and the code that ran it.
def declared() -> dict:
    return json.loads(DECLARATION.read_text())


def panel_types() -> dict[str, str]:
    """Nucleic-acid type per accession, from the declared panel.

    `matched_specificity.ladder_retention` takes `types` as an argument precisely so a
    second panel does not have to edit the first panel's file, and it raises on an
    accession it was not given rather than guessing from a name.
    """
    return {a: g["type"] for a, g in json.loads(PANEL.read_text())["genomes"].items()}


def panel_meta() -> dict[str, dict]:
    return json.loads(PANEL.read_text())["genomes"]


# --------------------------------------------------------------------------- build

def build(out: Path, panel_fa: Path, seed: int, background_n: int) -> dict:
    """The ladder, the shuffled null and the background sample.

    The ladder comes from `opensource_bench.build_panel`, imported: the mutator, the naming
    scheme and the row table are the ones every published rung in this repo was made with,
    and a second copy of a mutation loop is the shuffle bug waiting to happen again.
    """
    out.mkdir(parents=True, exist_ok=True)
    d = declared()
    rates = tuple(d["ladder"]["rungs"])
    seeds = int(d["ladder"]["seeds"])
    man = {"panel": build_panel(out, panel_fa, seed, seeds, rates)}
    man["panel"]["rungs"] = list(rates)

    # The null is r00-only, 5 seeds: build_panel writes a shuffled row per genome per seed
    # already, so this is what it emits and no second shuffle is written here.
    rows = list(csv.DictReader((out / "panel_rows.tsv").open(), delimiter="\t"))
    man["panel"]["rows"] = len(rows)
    man["panel"]["shuffled_rows"] = sum(1 for r in rows if r["arm"] == "shuffled")

    # ---- background: the Kraken2-named, protein-coding arm, sampled.
    arms, _ = background_arms(PROD_EVIDENCE)
    full = arms["background_taxonomic"]
    rng = random.Random(seed)
    sample = sorted(rng.sample(full, min(background_n, len(full))))
    contigs = read_fasta(PROD_CONTIGS)
    missing = [c for c in sample if c not in contigs]
    if missing:
        raise SystemExit(
            f"{len(missing)} sampled background contigs are not in {PROD_CONTIGS.name} "
            f"(first: {missing[:3]}); a background arm that silently loses members reads "
            f"as a lower false-call rate")
    write_fasta(out / "background.fa", {c: contigs[c] for c in sample}, sample)
    man["background"] = {
        "arm": "background_taxonomic, sampled",
        "full_arm": len(full), "sampled": len(sample), "seed": seed,
        "median_length_nt": sorted(len(contigs[c]) for c in sample)[len(sample) // 2],
        "total_nt": sum(len(contigs[c]) for c in sample),
        "what_it_bounds": ("an UPPER bound on each tool's false-call rate, by name: a contig "
                           "Kraken2 placed outside Viruses is not established as non-viral, "
                           "and a bacterial contig carrying a prophage genuinely contains "
                           "viral protein"),
    }
    (out / "background_members.txt").write_text("".join(f"{c}\n" for c in sample))
    return man


# --------------------------------------------------------------- removal-tier indexes

def tier_removed(src_faa: Path, hits: Path, min_identity: float, out_faa: Path) -> dict:
    """Drop every index protein a panel protein reaches at >= `min_identity`.

    WHY THIS TIER EXISTS. `self_removed_fasta` removes the panel genomes' own proteins and
    says in its own docstring that it leaves congeners in, so "held out" has meant "the
    genome itself is not in the database" and never "nothing related is". hapax's route is
    a homology search, so the second is the question Imo's "not settings?" actually asks of
    it. Removal is by MEASURED identity rather than by taxonomy on purpose: a name tells you
    what a curator called two things, and what a homology search can reach is an identity.

    THE DIRECTION OF THE REMOVAL'S OWN BIAS, since every number here ships with one: the
    hit table is DIAMOND, so a relative DIAMOND cannot find is not removed. The tiers
    therefore remove slightly LESS than they claim, which flatters hapax, and the deeper
    tiers flatter it more. A tier is an upper bound on hapax's retention at that distance.
    """
    doomed: set[str] = set()
    for row in search_hits.read_hits(hits, program="diamond_blastp"):
        if row["pident"] >= min_identity:
            doomed.add(row["sseqid"])
    if not doomed:
        raise SystemExit(
            f"no index protein reaches {min_identity}% identity to any panel protein in "
            f"{hits}, so this tier would remove nothing and read as a control that did")
    kept = dropped = 0
    opener = gzip.open if str(src_faa).endswith(".gz") else open
    with opener(src_faa, "rt") as fh, out_faa.open("w") as o:
        write = False
        for line in fh:
            if line.startswith(">"):
                write = line[1:].split()[0] not in doomed
                kept += write
                dropped += not write
            if write:
                o.write(line)
    return {"min_identity_percent": min_identity, "index_proteins_matched": len(doomed),
            "kept": kept, "dropped": dropped}


def build_tiers(out: Path, index_faa: Path, panel_cds_aa: Path, hits: Path,
                diamond: Path) -> dict:
    """Every declared removal tier, as its own DIAMOND database.

    The `self` tier is `self_removed_fasta`, imported unchanged, so this panel's self-removal
    is the same operation `results/bench_matched/` reported and the two columns are
    comparable. The identity tiers are built ON TOP of it, not instead of it: an index
    protein identical to a panel protein is removed by the self tier and would be removed by
    every identity tier too, and composing them means a tier is strictly a superset of the
    one above rather than a different removal.
    """
    out.mkdir(parents=True, exist_ok=True)
    tiers = {t["name"]: t for t in declared()["holdout_tiers"]["tiers"]}
    man: dict[str, dict] = {}

    self_faa = out / "index_self.faa"
    man["self"] = self_removed_fasta(index_faa, panel_cds_aa, self_faa)
    man["self"]["removes"] = tiers["self"]["removes"]
    for name in ("id90", "id70", "id50", "id30"):
        thr = float(name[2:])
        faa = out / f"index_{name}.faa"
        man[name] = tier_removed(self_faa, hits, thr, faa)
        man[name]["removes"] = tiers[name]["removes"]
        man[name]["dropped_including_self"] = man[name]["dropped"] + man["self"]["dropped"]
    for name in ("self", "id90", "id70", "id50", "id30"):
        subprocess.run([str(diamond), "makedb", "--in", str(out / f"index_{name}.faa"),
                        "-d", str(out / f"index_{name}"), "--quiet"], check=True)
    return man


# --------------------------------------------------------------------------- report

def hapax_best(hits: Path) -> dict[str, float]:
    """Best bitscore per query - the production rule, `classify_contigs.py`'s."""
    best: dict[str, float] = {}
    for row in search_hits.read_hits(hits, program="diamond_blastx"):
        q = row["qseqid"]
        if row["bitscore"] > best.get(q, float("-inf")):
            best[q] = row["bitscore"]
    return best


def hapax_calls(hits: Path, bitscore: float) -> set[str]:
    return {q for q, b in hapax_best(hits).items() if b >= bitscore}


def per_genome(called: set[str], rows: list[dict], rung: str) -> dict:
    """Which genome a tool loses, at one rung, with its declared family and length beside it.

    An aggregate percentage says a tool lost a third of the panel; it never says which third,
    and `results/bench_matched/`'s own lesson is that the aggregate hid a one-sided split.
    This is the split one level further down, which is where "what limits DNA" has to be
    answered from.
    """
    meta = panel_meta()
    out: dict[str, dict] = {}
    for row in rows:
        key = "shuffled" if row["arm"] == "shuffled" else f"r{int(float(row['rate'])*100):02d}"
        if key != rung:
            continue
        acc = genome_of(row["name"])
        e = out.setdefault(acc, {"seeds": 0, "called": 0, "type": meta[acc]["type"],
                                 "family": meta[acc]["family"], "name": meta[acc]["name"],
                                 "length_nt": meta[acc]["length_nt"]})
        e["seeds"] += 1
        e["called"] += row["name"] in called
    for e in out.values():
        e["percent"] = round(100 * e["called"] / e["seeds"], 1)
    return out


def index_coverage(hits: Path, panel_cds_aa: Path) -> dict:
    """Per genome: how much of it the index actually holds, and its best non-self relative.

    PREDICTION P5 IN THE DECLARATION IS ABOUT THIS COLUMN. "What limits DNA" has two
    candidate answers that look the same in a retention curve - the index does not cover the
    family, or it covers it and the calling threshold throws it away - and they are told
    apart by asking, per genome, how many of its proteins have a relative in the index at all
    and how good the best one is once the genome itself is removed.

    `best_other_pident` is the highest identity to an index protein that is NOT a byte copy
    of the query, which is the retention a self-removed index could possibly deliver for that
    genome. It is a per-protein maximum aggregated as a per-genome median, because a genome's
    own genes differ by a median 17.4 points (SPEC 2.2) and a bare maximum reads the most
    conserved gene and calls it the genome's distance.
    """
    own: dict[str, set[str]] = collections.defaultdict(set)
    for line in panel_cds_aa.read_text().splitlines():
        if line.startswith(">"):
            # `>lcl|NC_001422.1_prot_NP_040703.1_1 [gene=A] ...`
            q = line[1:].split()[0]
            own[q.split("|", 1)[-1].split("_prot_")[0]].add(q)
    best_self: dict[str, float] = {}
    best_other: dict[str, float] = {}
    subjects: dict[str, set[str]] = collections.defaultdict(set)
    for row in search_hits.read_hits(hits, program="diamond_blastp"):
        q, s, p = row["qseqid"], row["sseqid"], row["pident"]
        if p >= 100.0 and row["length"] >= 0.98 * row["qlen"]:
            best_self[q] = max(best_self.get(q, 0.0), p)
        else:
            best_other[q] = max(best_other.get(q, 0.0), p)
            subjects[q].add(s)
    meta = panel_meta()
    out = {}
    for acc, prots in sorted(own.items()):
        if acc not in meta:
            raise SystemExit(f"{acc!r} came out of {panel_cds_aa.name} and is not declared "
                             f"in {PANEL.name}")
        others = sorted(best_other.get(p, 0.0) for p in prots)
        out[acc] = {
            "type": meta[acc]["type"], "family": meta[acc]["family"],
            "name": meta[acc]["name"], "length_nt": meta[acc]["length_nt"],
            "proteins": len(prots),
            "proteins_in_index_verbatim": sum(1 for p in prots if p in best_self),
            "proteins_with_any_other_relative": sum(1 for p in prots if p in best_other),
            "median_best_other_pident": round(others[len(others) // 2], 1) if others else None,
            "max_best_other_pident": round(others[-1], 1) if others else None,
            "distinct_index_subjects": len({s for p in prots for s in subjects.get(p, ())}),
        }
    return out


#: The length-matched band, declared here because it is a control and not a result.
#:
#: WHY IT IS NEEDED AND WHY NOBODY NEEDED IT BEFORE. Every tool here benefits from length -
#: hapax calls a contig viral on ONE protein hit over bitscore 50, so a 330 kb chlorovirus
#: offers it 800 chances and a 1,768 nt circovirus offers it two; geNomad's marker
#: enrichment and VirSorter2's gene-count floors are length-dependent in the same
#: direction. And the grown DNA panel is much longer than the RNA one: a median 41 kb
#: against 7.4 kb, because that is what DNA viruses are. So a bare DNA-against-RNA split
#: confounds nucleic-acid type with genome length, in the direction that FLATTERS DNA
#: retention for every tool. The 12-genome panel had the same confound and no way to see
#: it. Restricting both sides to genomes at or under 10,000 nt leaves 7 DNA and 14 RNA, and
#: a split that survives that restriction is about the virus rather than about its size.
LENGTH_MATCHED_MAX_NT = 10_000


def length_matched_rows(rows: list[dict]) -> list[dict]:
    meta = panel_meta()
    return [r for r in rows
            if meta[genome_of(r["name"])]["length_nt"] <= LENGTH_MATCHED_MAX_NT]


def upstream_declaration_hashes(paths: list[str]) -> dict:
    """The declaration hash each earlier manifest recorded, as it recorded it.

    WHY. `experiments/dna_arm.json` is amended rather than rewritten, which is the right
    mechanism for a pre-registration but means its sha256 changes after arms have run
    against an earlier version of it. CLAUDE.md's rule is that a provenance change forces
    a re-run; an amendment that corrects a sentence about a tool's flag does not change
    what any arm did, so what is owed is not a re-run but a visible chain. This reads the
    `build` and `tiers` manifests and reports the hash each one holds. Where they differ
    from the hash stamped above, the amendment landed between them, and the amendment
    itself is dated.
    """
    found = {}
    for spec in paths:
        path = Path(spec)
        if not path.exists():
            raise SystemExit(f"{path} does not exist; an upstream manifest named and not "
                             f"found is a broken chain, not an absent one")
        found[path.name] = json.loads(path.read_text()).get("declaration_sha256")
    return found or {"note": "no upstream manifest was named"}


def rung_of(row: dict) -> str:
    """The rung key for a ladder row, in `ladder_retention`'s own spelling."""
    if row["arm"] == "shuffled":
        return "shuffled"
    return f"r{int(float(row['rate']) * 100):02d}"


def report(out: Path, rows_tsv: Path, identity_hits: Path, hapax: list[str],
           tools: list[str], background_members: Path, coverage: dict | None,
           seed: int, genes_tsv: list[str] | None = None,
           contests: list[str] | None = None,
           contest_cellular: str | None = None,
           tool_queries: list[str] | None = None,
           upstream_manifests: list[str] | None = None,
           cue_hits: list[str] | None = None) -> dict:
    rows = list(csv.DictReader(rows_tsv.open(), delimiter="\t"))
    # The FASTA each tool was actually handed, where that is not the whole ladder.
    tool_asked: dict[str, set[str]] = {}
    for spec in (tool_queries or []):
        label, _, path = spec.partition("=")
        tool_asked[label] = set(read_fasta(Path(path)))
    types = panel_types()
    bg = [l.strip() for l in background_members.open() if l.strip()]
    res: dict = {
        "seed": seed,
        "declaration_sha256": provenance._sha(DECLARATION),
        "panel_sha256": provenance._sha(PANEL),
        # The declaration is amended, never edited, so its hash moves when an amendment
        # lands - and the manifests the earlier arms wrote carry the hash as it was then.
        # A report that stamped only the current hash would read as though every arm had
        # been run against this version of the declaration. These are the hashes the
        # upstream manifests actually hold, so the chain is readable rather than implied.
        "declaration_sha256_in_upstream_manifests":
            upstream_declaration_hashes(upstream_manifests or []),
        "panel": {"genomes": len(panel_meta()),
                  "DNA": sum(1 for t in types.values() if t == "DNA"),
                  "RNA": sum(1 for t in types.values() if t == "RNA"),
                  "ladder_rows": len(rows)},
        "realised_identity": realised_identity(identity_hits, rows),
        "runs": {},
    }
    # ---- hapax: one entry per removal tier x operating point, `label:bitscore=hits.tsv`
    for spec in hapax:
        label, _, rest = spec.partition(":")
        bitscore, _, path = rest.partition("=")
        best = hapax_best(Path(path))
        calls = {q for q, b in best.items() if b >= float(bitscore)}
        panel_calls = {c for c in calls if c not in set(bg)}
        res["runs"][label] = {
            "tool": "protein_tier", "operating_bitscore": float(bitscore),
            "scored": "all",
            "ladder": ladder_retention(panel_calls, rows, types=types),
            "_calls": panel_calls, "_scores": best, "_grid": "bitscore",
        }
    # ---- competitors: `label|parser:arm=path`
    for spec in tools:
        head, _, path = spec.partition("=")
        label, _, parser_arm = head.partition("|")
        parser, _, arm = parser_arm.partition(":")
        if not parser:
            parser, arm = label, parser_arm
        try:
            parsed = PARSERS[parser](Path(path))
        except ToolOutputMissing as exc:
            raise SystemExit(f"{label} {arm}: {exc}")
        entry = res["runs"].setdefault(label, {"tool": parser})
        scored = parsed["scored"]
        n_scored = None if scored is None else (
            None if scored == "all" else len(scored))
        if arm == "background":
            entry["background"] = competitor_entry(
                asked=len(bg), called=len(parsed["calls"] & set(bg)), scored=n_scored)
            entry["_bg_scores"] = parsed.get("score") or {}
        else:
            asked = tool_asked.get(label)
            entry["ladder"] = ladder_retention(
                parsed["calls"], rows if asked is None
                else [r for r in rows if r["name"] in asked], types=types)
            if asked is not None:
                entry["rungs_not_asked"] = sorted(
                    {rung_of(r) for r in rows} - {rung_of(r) for r in rows
                                                  if r["name"] in asked})
            entry["_calls"] = parsed["calls"]
            entry["_scores"] = parsed.get("score") or {}
            entry["scored_on_ladder"] = "all" if scored in (None, "all") else len(scored)
            if scored is None:
                entry["scored_on_ladder"] = "unknown - the tool's output does not say"
    # ---- hapax's own background rate, at each operating point it was read at
    for spec in hapax:
        label, _, rest = spec.partition(":")
        bitscore, _, path = rest.partition("=")
        p = Path(path).with_name(Path(path).name.replace("panel", "background"))
        if p.exists():
            bgbest = hapax_best(p)
            calls = {q for q, b in bgbest.items() if b >= float(bitscore)}
            res["runs"][label]["background"] = competitor_entry(
                asked=len(bg), called=len(calls & set(bg)), scored=None)
            res["runs"][label]["_bg_scores"] = bgbest
    lm = length_matched_rows(rows)
    res["length_matched_control"] = {
        "max_nt": LENGTH_MATCHED_MAX_NT, "rows": len(lm),
        "DNA_genomes": len({genome_of(r["name"]) for r in lm
                            if types[genome_of(r["name"])] == "DNA"}),
        "RNA_genomes": len({genome_of(r["name"]) for r in lm
                            if types[genome_of(r["name"])] == "RNA"}),
        "why": ("the DNA panel's median genome is 41 kb and the RNA panel's 7.4 kb, and "
                "every tool here benefits from length, so an unrestricted DNA-against-RNA "
                "split confounds type with size in the direction that flatters DNA"),
    }
    for label, entry in res["runs"].items():
        if "_calls" in entry:
            asked = tool_asked.get(label)
            entry["ladder_length_matched"] = ladder_retention(
                entry["_calls"], lm if asked is None
                else [r for r in lm if r["name"] in asked], types=types)
            entry["per_genome_r20"] = per_genome(entry.pop("_calls"), rows, "r20")
        scores = entry.pop("_scores", None)
        bg_scores = entry.pop("_bg_scores", None) or {}
        grid = BITSCORE_GRID if entry.pop("_grid", None) == "bitscore" else SCORE_GRID
        if scores:
            entry["score_curve"] = score_curve(scores, rows, bg_scores, bg, grid)
        elif scores is not None:
            entry["score_curve"] = ("the tool's output carries no per-sequence score for "
                                    "this arm, so no curve can be read - a census, not an "
                                    "empty curve")
    if coverage:
        res["index_coverage"] = coverage
    # One census per marker set, LABELLED. The two differ enormously - T4 carries 248
    # markers on the full set and 102 on the reduced one - so a census with no label is a
    # number without its operating point, which is this repo's first rule.
    for spec in (genes_tsv or []):
        label, _, path = spec.partition("=")
        res.setdefault("genomad_gene_census_r00", {})[label] = genomad_gene_census(
            Path(path))
    # The genome-level cue, computed here rather than by hand. An earlier draft of
    # results/dna_arm/REPORT.md carried this table typed into prose and cited a TABLES.md
    # section that did not exist, which is the thing CLAUDE.md's "figures are generated
    # from committed result files" rule is about.
    for spec in (cue_hits or []):
        rung, _, path = spec.partition("=")
        res.setdefault("genome_level_cues", {})[rung] = genome_level_cues(
            Path(path), rows, rung)
    if contests:
        if not contest_cellular:
            raise SystemExit("--contest needs --contest-cellular PANEL,BG: the contest is "
                             "a comparison against a cellular index and cannot run with "
                             "one side missing")
        cp, _, cb = str(contest_cellular).partition(",")
        res["region_contest"] = {}
        for spec in contests:
            label, _, paths = spec.partition("=")
            vp, _, vb = paths.partition(",")
            res["region_contest"][label] = contested(
                Path(vp), Path(cp), rows, bg, Path(vb) if vb else None,
                Path(cb) if cb else None)
    res["provenance"] = provenance.provenance(__file__)
    out.mkdir(parents=True, exist_ok=True)
    (out / f"dna_arm_s{seed}.json").write_text(
        json.dumps(res, indent=2, sort_keys=True) + "\n")
    return res


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd", required=True)

    b = sub.add_parser("build", help="the ladder, the null and the background sample")
    b.add_argument("--out", type=Path, required=True)
    b.add_argument("--panel", type=Path, required=True)
    b.add_argument("--seed", type=int, default=1)
    b.add_argument("--background", type=int, default=2000)

    t = sub.add_parser("tiers", help="the removal-tier indexes")
    t.add_argument("--out", type=Path, required=True)
    t.add_argument("--index-fasta", type=Path, required=True)
    t.add_argument("--panel-cds-aa", type=Path, required=True)
    t.add_argument("--hits", type=Path, required=True,
                   help="DIAMOND blastp of the panel's CDS translations against the index")
    t.add_argument("--diamond", type=Path, required=True)
    t.add_argument("--seed", type=int, default=1)

    r = sub.add_parser("report", help="collect every arm")
    r.add_argument("--out", type=Path, required=True)
    r.add_argument("--panel-rows", type=Path, required=True)
    r.add_argument("--panel-identity-hits", type=Path, required=True)
    r.add_argument("--background-members", type=Path, required=True)
    r.add_argument("--hapax", action="append", default=[], metavar="LABEL:BITSCORE=HITS")
    r.add_argument("--tool", action="append", default=[], metavar="LABEL|PARSER:ARM=PATH")
    r.add_argument("--tool-query", action="append", default=[], metavar="LABEL=FASTA",
                   help="the FASTA a tool was actually handed. A rung absent from it is "
                        "reported as not asked rather than as 0%%: VirSorter2 gets a rung "
                        "subset for cost (declaration amendment 1), and a rung it never "
                        "saw and a rung it scored nothing on are not the same thing")
    r.add_argument("--coverage-hits", type=Path, default=None)
    r.add_argument("--cue-hits", action="append", default=[], metavar="RUNG=HITS",
                   help="a hit table to read the genome-level cue off, at one rung")
    r.add_argument("--upstream-manifest", action="append", default=[], metavar="PATH",
                   help="a manifest an earlier stage wrote. Its recorded declaration "
                        "hash is carried into this report, because the declaration is "
                        "amended rather than edited and its hash therefore moves after "
                        "arms have run against an earlier version of it")
    r.add_argument("--contest", action="append", default=[],
                   metavar="LABEL=VIRAL_PANEL,VIRAL_BG",
                   help="apply the shipped region contest to a hapax tier; needs "
                        "--contest-cellular")
    r.add_argument("--contest-cellular", type=Path, default=None,
                   metavar="PANEL,BG")
    r.add_argument("--genes-tsv", action="append", default=[],
                   metavar="LABEL=PATH",
                   help="geNomad's own gene table, for the gene-calling and "
                        "marker-coverage census that separates the three reasons a tool "
                        "loses a genome")
    r.add_argument("--panel-cds-aa", type=Path, default=None)
    r.add_argument("--seed", type=int, default=1)

    args = ap.parse_args()
    if args.cmd == "build":
        man = build(args.out, args.panel, args.seed, args.background)
        man["declaration_sha256"] = provenance._sha(DECLARATION)
        man["provenance"] = provenance.provenance(__file__)
        (args.out / f"dna_arm_build_s{args.seed}.json").write_text(
            json.dumps(man, indent=2, sort_keys=True) + "\n")
        print(json.dumps({k: v for k, v in man.items() if k != "provenance"}, indent=2))
    elif args.cmd == "tiers":
        man = build_tiers(args.out, args.index_fasta, args.panel_cds_aa, args.hits,
                          args.diamond)
        doc = {"tiers": man, "declaration_sha256": provenance._sha(DECLARATION),
               "provenance": provenance.provenance(__file__)}
        (args.out / f"dna_arm_tiers_s{args.seed}.json").write_text(
            json.dumps(doc, indent=2, sort_keys=True) + "\n")
        print(json.dumps(man, indent=2))
    else:
        cov = None
        if args.coverage_hits:
            if not args.panel_cds_aa:
                raise SystemExit("--coverage-hits needs --panel-cds-aa")
            cov = index_coverage(args.coverage_hits, args.panel_cds_aa)
        res = report(args.out, args.panel_rows, args.panel_identity_hits, args.hapax,
                     args.tool, args.background_members, cov, args.seed, args.genes_tsv,
                     args.contest, args.contest_cellular, args.tool_query,
                     args.upstream_manifest, args.cue_hits)
        print(json.dumps({k: v for k, v in res.items()
                          if k not in ("provenance", "index_coverage")}, indent=2)[:4000])



#: The score-curve grid, as fractions of each tool's own range. geNomad, Jaeger and
#: VirSorter2 all score 0-1; hapax's DIAMOND bitscore does not, so it gets its own grid.
SCORE_GRID = tuple(round(x / 20, 2) for x in range(21))
BITSCORE_GRID = (0, 20, 30, 40, 50, 60, 80, 100, 150, 200, 300, 500)


def score_curve(scores: dict[str, float], rows: list[dict], bg_scores: dict[str, float],
                bg_members: list[str], grid, rung: str = "r20") -> list[dict]:
    """One tool's retention, null and background rate as a function of its own threshold.

    WHY A CURVE RATHER THAN A SETTING. geNomad's `--relaxed` preset lifts r20 retention from
    54.0% to 89.5% and its shuffled null from 1.0% to 60.5% in the same move, and its r40
    then reads above its r20 - a decay axis going the wrong way, which is what a tool
    calling almost everything looks like. The declaration's rule disqualifies that setting.
    But the preset moves two knobs at once (it removes the post-classification filters AND
    leaves the score floor at zero), so "the only flag that closes the gap is unusable" is
    not the same claim as "the tool cannot get there". The curve separates them, and it
    picks no threshold: the two points that need no choice are where a tool's shuffled null
    is zero and wherever its own default sits.

    WHAT IT CANNOT DO, stated because it would otherwise be read as more than it is: it
    thresholds a SCORE. It cannot re-impose a filter a preset removed, so a point on
    geNomad's curve is "`--relaxed`, plus a score floor" and never "geNomad at a setting it
    has a flag for". And a sequence a tool never scored is absent from `scores`, which
    counts as not called at every threshold - the refusal census belongs beside the curve.
    """
    want = [r for r in rows if (
        "shuffled" if r["arm"] == "shuffled" else f"r{int(float(r['rate'])*100):02d}") == rung]
    null = [r for r in rows if r["arm"] == "shuffled"]
    types = panel_types()
    out = []
    for thr in grid:
        called = {k for k, v in scores.items() if v >= thr}
        bgc = {k for k, v in bg_scores.items() if v >= thr} & set(bg_members)
        def frac(rs, t=None):
            rs = [r for r in rs if t is None or types[genome_of(r["name"])] == t]
            return round(100 * sum(r["name"] in called for r in rs) / len(rs), 1) if rs else None
        out.append({
            "threshold": thr,
            f"{rung}_percent": frac(want), f"{rung}_percent_DNA": frac(want, "DNA"),
            f"{rung}_percent_RNA": frac(want, "RNA"),
            "shuffled_percent": frac(null),
            "background_rate": (round(len(bgc) / len(bg_members), 6)
                                if bg_members else None),
        })
    return out


def genomad_gene_census(genes_tsv: Path, rung: str = "r00") -> dict:
    """Per genome: genes called, genes carrying a marker, genes carrying a virus hallmark.

    WHY THIS IS THE DIAGNOSTIC AND NOT A CURIOSITY. "What limits DNA" and "what limits
    geNomad" each have three candidate answers that look identical in a retention curve,
    and this table separates them, because geNomad's own gene table records all three:

      * it called no genes - a GENE-CALLING failure, which for pyrodigal-gv on a short
        ssDNA genome or an overlapping-ORF phage is a real possibility and not a remote one;
      * it called genes and none carried a marker - its MARKER SET does not cover the
        family, which is the index-coverage answer;
      * it called genes carrying markers and hallmarks and still did not report the
        sequence - its THRESHOLDS and post-classification filters threw it away, which is
        the answer a flag can fix.

    hapax's protein tier calls no genes at all (DIAMOND blastx translates six frames), so
    the first row of that list cannot limit hapax and can limit both competitors. That
    asymmetry is the most useful thing in the table and it is not visible from any
    retention number.

    Read at r00 by default: an unmutated published genome is where a gene-calling or
    marker-coverage failure is a property of the tool rather than of the ladder.
    """
    rows = list(csv.DictReader(genes_tsv.open(), delimiter="\t"))
    if not rows:
        raise SystemExit(f"{genes_tsv} has no gene rows; an empty gene table and a run that "
                         f"never annotated are not the same thing")
    meta = panel_meta()
    out: dict[str, dict] = {}
    for r in rows:
        # `NC_001422.1__r00__s1_1`: the sequence name with a trailing `_<ordinal>`.
        seq = r["gene"].rsplit("_", 1)[0]
        if f"__{rung}__" not in seq and not (rung == "r00" and "__r00__" in seq):
            continue
        acc = genome_of(seq)
        e = out.setdefault(acc, {"genes": 0, "with_marker": 0, "virus_hallmark": 0,
                                 "uscg": 0, "sequences": set()})
        e["sequences"].add(seq)
        e["genes"] += 1
        e["with_marker"] += r["marker"] not in ("NA", "")
        e["virus_hallmark"] += r["virus_hallmark"] == "1"
        e["uscg"] += r["uscg"] == "1"
    for acc, e in out.items():
        n = len(e.pop("sequences"))
        e["rung_sequences"] = n
        for k in ("genes", "with_marker", "virus_hallmark", "uscg"):
            e[f"{k}_per_sequence"] = round(e[k] / n, 1)
        m = meta[acc]
        e.update({"type": m["type"], "family": m["family"], "name": m["name"],
                  "length_nt": m["length_nt"],
                  "declared_cds": None})
    return out


#: Weak per-HSP floors for the multi-hit cues. 50 is the production floor; the cues are
#: asked at floors BELOW it, because a cue only earns its place if evidence too weak to
#: call on its own becomes callable when several pieces agree.
CUE_FLOORS = (20.0, 30.0, 40.0, 50.0)


def genome_level_cues(hits: Path, rows: list[dict], rung: str) -> list[dict]:
    """Does agreement across several weak hits beat one strong hit?

    WHY THIS IS ASKED. geNomad and VirSorter2 both decide with a genome-level statistic -
    marker enrichment over genes, hallmark counts, gene density - while hapax's protein
    tier decides on ONE number, the best bitscore on the contig. The coordinator's question
    was whether a cue of that shape would add anything here, and it can be asked for free
    from the hit tables already written, because every HSP is in them and the production
    rule simply discards all but the maximum.

    Three rules, each at four per-HSP floors, with the shuffled null of the SAME rule beside
    it, because a rule that lowers its floor and keeps its retention has only moved the
    threshold:

      * `best`      - the production rule. One HSP at or above the floor.
      * `subjects2` - two or more DISTINCT index proteins at or above the floor. The
                      cheapest genome-level cue there is: two different viral proteins
                      recognising the same contig.
      * `coverage`  - the union of HSP query intervals at or above the floor covers at
                      least 5% of the sequence. Distinct from `subjects2`: one long weak
                      alignment passes this and fails that.

    WHAT IT CANNOT SAY. These are genome-length sequences. A rule needing two proteins is
    easy on 330 kb and impossible on a 450 nt contig, which is what this library actually
    holds, so a gain here is an upper bound on what the same cue would buy in production and
    the per-type and per-length splits are the only readable form of it.
    """
    want = {r["name"] for r in rows if (
        "shuffled" if r["arm"] == "shuffled" else
        f"r{int(float(r['rate'])*100):02d}") == rung}
    null = {r["name"] for r in rows if r["arm"] == "shuffled"}
    types = panel_types()
    per: dict[str, list[dict]] = collections.defaultdict(list)
    for row in search_hits.read_hits(hits, program="diamond_blastx"):
        if row["qseqid"] in want or row["qseqid"] in null:
            per[row["qseqid"]].append(row)

    def passes(name: str, floor: float, rule: str) -> bool:
        rs = [r for r in per.get(name, ()) if r["bitscore"] >= floor]
        if not rs:
            return False
        if rule == "best":
            return True
        if rule == "subjects2":
            return len({r["sseqid"] for r in rs}) >= 2
        spans = sorted((min(r["qstart"], r["qend"]), max(r["qstart"], r["qend"]))
                       for r in rs)
        covered, end = 0, -1
        for a, b in spans:
            a = max(a, end + 1)
            if b >= a:
                covered += b - a + 1
                end = b
        qlen = rs[0]["qlen"]
        return qlen > 0 and covered / qlen >= 0.05

    out = []
    for floor in CUE_FLOORS:
        for rule in ("best", "subjects2", "coverage"):
            def frac(names, t=None):
                ns = [n for n in names if t is None or types[genome_of(n)] == t]
                return (round(100 * sum(passes(n, floor, rule) for n in ns) / len(ns), 1)
                        if ns else None)
            out.append({"floor_bitscore": floor, "rule": rule,
                        f"{rung}_percent": frac(want),
                        f"{rung}_percent_DNA": frac(want, "DNA"),
                        f"{rung}_percent_RNA": frac(want, "RNA"),
                        "shuffled_percent": frac(null)})
    return out


def contested(viral_hits: Path, cellular_hits: Path, rows: list[dict],
              bg_members: list[str], bg_viral: Path | None,
              bg_cellular: Path | None) -> dict:
    """hapax's ladder and background rate AFTER the shipped region contest.

    WHY THIS ARM IS NOT OPTIONAL, AND WHY LEAVING IT OUT WOULD HAVE BEEN THE UNFAIR MOVE.
    Every hapax row elsewhere in this run is the protein tier's raw rule - best bitscore per
    sequence over the operating floor - which is what `results/bench_matched/` compared and
    which reads 18.1% on the real-background arm. But the cascade on `main` does not ship
    that rule any more: `results/region_contest/` added the test that a region is a viral
    call only where its best viral HSP beats the best overlapping CELLULAR one, and that
    takes the same arm to 1.80% at zero measured cost on the ladder. So quoting hapax's
    18.1% against geNomad's filtered 0.10% compares a pre-filter stage to a post-filter one,
    in the direction that flatters geNomad, and quoting hapax's raw retention against
    geNomad's filtered retention flatters hapax. Both halves have to move together or
    neither does.

    `region_contest.apply_arm` and `region_contest.ladder` are imported at the declaration's
    production point, which `region_contest.json` carries and the module reads rather than
    defaulting. Nothing about the rule is re-typed here.
    """
    import region_contest as rc
    overlap, margin = rc.production_point()
    vl = rc.read_hsps(viral_hits)
    cl = rc.read_hsps(cellular_hits)
    out = {"production_point": {"overlap": overlap, "margin": margin},
           "ladder": rc.ladder(rows, vl, cl, overlap=overlap, margin=margin,
                               operating_bitscore=OPERATING_BITSCORE,
                               types=panel_types())}
    # THE TWO INSTRUMENTS DISAGREE, AND CHASING IT CAME FIRST. `region_contest.read_hsps`
    # drops every HSP with an e-value above 1e-5; `classify_contigs.py`'s identification
    # rule is the maximum bitscore against --operating-bitscore with DIAMOND's own
    # `--evalue 10` and no significance gate at all. So the contest's "before" population
    # is a SUBSET of the cascade's calls, and the gap is not uniform: it is zero on the
    # full index and 20 of 881 at the id50 tier, every one of them a long DNA genome
    # (34 kb to 330 kb) carrying a bitscore of 51-57 at an e-value of 1.1e-5 to 4.8e-4.
    # That is arithmetic, not coincidence - e-value scales with search space, so on a long
    # query a bitscore that clears the floor need not clear 1e-5 - and it means the gate
    # excludes exactly the regime this project is pointed at: long sequence, weak remote
    # hit. Direction: those calls are never contested, so they ship unexamined. Recorded
    # here with both counts rather than reconciled, and named as open for the thread that
    # owns `viral_calls.py`.
    cascade = {q for q, v in rc.read_hsps(viral_hits, program="diamond_blastx").items()}
    raw_best = hapax_best(viral_hits)
    out["significance_gate"] = {
        "cascade_rule_calls": sum(1 for b in raw_best.values() if b >= OPERATING_BITSCORE),
        "contest_visible_calls": sum(
            1 for v in rc.read_hsps(viral_hits).values()
            if max(h["bits"] for h in v) >= OPERATING_BITSCORE),
        "contest_significance_evalue": rc.SIGNIFICANCE,
        "note": ("the contest sees fewer calls than the cascade makes, so the difference "
                 "ships uncontested; it is zero where hits are strong and appears only on "
                 "long sequences with weak remote hits"),
    }
    del cascade
    if bg_viral and bg_cellular and bg_viral.exists() and bg_cellular.exists():
        out["background"] = rc.apply_arm(
            bg_members, rc.read_hsps(bg_viral), rc.read_hsps(bg_cellular),
            overlap=overlap, margin=margin, operating_bitscore=OPERATING_BITSCORE)
        for k in ("kept", "lost"):
            out["background"].pop(k, None)
    return out


if __name__ == "__main__":
    main()
