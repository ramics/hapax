"""Read `structure_range`'s scoring passes into the numbers the report quotes.

WHY A SEPARATE SCRIPT. The scoring passes are hours of pyhmmer and ProstT5 and the
reading of them is seconds, so they are separated for the reason CLAUDE.md gives: a
manifest's `script_sha256` is taken when the manifest is written, and a reader that is
still being written cannot be edited while a scoring pass is in flight. It also means
every number below is reproducible from the committed score tables without re-running a
search, which is the property `results/distant_range/`'s tables generator has.

WHAT IT DECIDES, and each of these is a declared rule rather than a choice made here:

* **The matched threshold is fitted on the null pool over the FULL atlas**, not over each
  genome's surviving library. The full atlas gives a null query the most families to score
  against and therefore the highest best-score, so a threshold fitted there is the
  STRICTER one and every tier's placement count is conservative. Fitting per tier would
  make the operating point move with the treatment, which is the defect
  `results/divergence_calibration/` found in a denominator that moved with its own ladder.

* **The false-positive unit is one (null query, superfamily) pair**, cognate's own unit,
  with a pair the search never reported counted as `-inf` rather than dropped. The
  per-query rate -- the share of null queries whose best score clears the threshold -- is
  the operating quantity and is reported beside it.

* **Two nulls, and they control different steps.** The contig shuffle runs the dinucleotide
  shuffle, the gene caller and the translator, so it controls all three -- but a shuffled
  genome has no long open reading frames, so it CANNOT be length-matched: measured here at
  a median 141 residues against the real queries' 659. The protein shuffle is length- and
  composition-matched exactly, and skips the gene caller. Neither alone is the control; the
  threshold is fitted on both and the stricter one is the headline's.

* **Both denominators, always**: genes asked and genomes asked. A genome is reached when
  any of its queried genes places.
"""
from __future__ import annotations

import argparse
import collections
import csv
import gzip
import json
import math
import statistics
import sys
import time
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))

import numpy as np  # noqa: E402

import profile_arms as PA  # noqa: E402
import provenance  # noqa: E402
import structure_range as SR  # noqa: E402
import structure_sort as SS
import distant_range_panel as DRP  # noqa: E402

#: The null sets, in the order their thresholds are reported. `protnull` is the one the
#: headline threshold comes from unless it is the more permissive of the two.
NULL_SETS = ("protnull", "null")


def load_sets(work: Path, names: list[str]) -> dict[str, dict[str, str]]:
    out = {}
    for name in names:
        path = work / f"{name}.faa"
        if path.exists():
            out[name] = SS.read_fasta(path)
    return out


def matched_thresholds(scores: dict[str, dict[str, float]], nulls: dict[str, dict],
                        n_families: int, fpr: float) -> dict:
    """A threshold per null set, on both units, with the loudest null beside it.

    TWO UNITS, AND THE HEADLINE USES THE ONE THE DECISION IS MADE IN (amendment 4). A
    negative as one (null query, superfamily) PAIR is cognate's unit, and it is the right
    one there because its positives are pairs too: the question is whether a held-out
    family member is recovered BY ITS OWN FAMILY. Here the decision is per query -- does
    this gene place in any superfamily at all -- so a per-pair rate of 1e-3 over 1,245
    families is a per-QUERY rate of about 0.7, and the threshold it fits is permissive by
    two orders of magnitude. Measured on this run: the pair unit gives 30.4 bits for the
    3Di arm, at which 25.7% of null queries place. Both are reported; the per-query one is
    what every count in this report is read at.
    """
    out = {}
    for name, proteins in nulls.items():
        queries = sorted(proteins)
        pool = []
        for query in queries:
            row = scores.get(query, {})
            pool.extend(row.values())
            pool.extend([-math.inf] * (n_families - len(row)))
        pair_value, pair_resolvable = PA.threshold_at_fpr(
            np.array(pool, dtype=float), fpr)
        best = [max(scores.get(q, {}).values(), default=-math.inf) for q in queries]
        value, resolvable = PA.threshold_at_fpr(np.array(best, dtype=float), fpr)
        finite = [b for b in best if math.isfinite(b)]
        fired = [b for b in best if b >= value]
        pair_fired = [b for b in best if b >= pair_value]
        out[name] = {
            "queries": len(queries),
            "pairs": len(pool),
            "pairs_scored": sum(1 for p in pool if math.isfinite(p)),
            "fpr_asked": fpr,
            "unit": "one null QUERY; the pair-unit threshold is beside it",
            "threshold": None if math.isinf(value) else round(value, 3),
            "resolvable": bool(resolvable),
            "threshold_pair_unit": None if math.isinf(pair_value) else round(pair_value, 3),
            "pair_unit_resolvable": bool(pair_resolvable),
            "per_query_rate_at_the_pair_unit_threshold": round(
                len(pair_fired) / max(1, len(queries)), 5),
            "per_query_rate_at_this_threshold": round(
                len(fired) / max(1, len(queries)), 5),
            "loudest_best_score": round(max(finite), 2) if finite else None,
            "margin_threshold_over_loudest": (
                round(value / max(finite), 2)
                if finite and max(finite) > 0 and math.isfinite(value) else None),
            "median_query_length": (
                statistics.median(len(v) for v in proteins.values())
                if proteins else None),
            "max_query_length": max((len(v) for v in proteins.values()), default=None),
        }
    return out


def tier_table(scores: dict[str, dict[str, float]], queries: dict[str, str],
               removed: dict[str, dict[str, list[str]]], threshold: float,
               genomes: list[str]) -> dict:
    """Genes placed and genomes reached, per tier, at one threshold."""
    by_genome: dict[str, list[str]] = collections.defaultdict(list)
    for query in queries:
        by_genome[SR.genome_of(query)].append(query)
    out = {}
    for tier in SR.TIERS:
        placed_genes, reached, rows = 0, [], []
        for genome in genomes:
            gone = set(removed.get(tier, {}).get(genome, ()))
            hit = False
            for query in by_genome.get(genome, ()):
                row = {sf: b for sf, b in scores.get(query, {}).items()
                       if sf not in gone}
                if not row:
                    continue
                sf = max(row, key=row.get)
                if row[sf] >= threshold:
                    placed_genes += 1
                    hit = True
                    rows.append((genome, query, sf, round(row[sf], 2), len(queries[query])))
            if hit:
                reached.append(genome)
        out[tier] = {
            "genes_placed": placed_genes,
            "genes_asked": len(queries),
            "genomes_reached": len(reached),
            "genomes_asked": len(genomes),
            "genomes_reached_list": sorted(reached)[:40],
            "placements": sorted(rows)[:200],
            "superfamilies": sorted({r[2] for r in rows}),
        }
    return out


BACKGROUND_TIER = "found_e3"


def read_types(path: Path) -> dict[str, str]:
    """DNA or RNA per accession, from the GenBank LOCUS molecule word.

    The SAME source and the same mapping `experiments/distant_range_panel.py` used, by
    import rather than by a second copy of the word list -- `ms-DNA` and `cRNA` both
    occur in the release and a bare `"DNA" in word` test reads `cRNA` correctly by
    accident. The label is carried with its known defect rather than fixed: 4 of the
    160 are wrong (`hapax-panel-type-labels-wrong`), and leaving them wrong is what
    keeps this column comparable to `results/dna_arm/` and `results/distant_range/`.
    """
    out: dict[str, str] = {}
    opener = gzip.open if path.suffix == ".gz" else open
    with opener(path, "rt") as handle:
        for line in handle:
            if line.startswith("LOCUS"):
                parts = line.split()
                word = parts[4] if len(parts) > 4 else ""
                # The gbff's LOCUS line carries the accession WITHOUT its version
                # ("NC_001447") while every other file here uses "NC_001447.1", which
                # `distant_range_panel.py` records as well. Both spellings are keyed so
                # a caller cannot silently get "?" for all 160.
                kind = DRP.MOLECULE_TYPE.get(word, word or "?")
                out[parts[1]] = kind
                out[parts[1].split(".")[0]] = kind
    return out


def type_of(types: dict[str, str], accession: str) -> str:
    return types.get(accession, types.get(accession.split(".")[0], "?"))


def type_split(scores: dict[str, dict[str, float]], queries: dict[str, str],
               removed: dict, types: dict[str, str], threshold: float,
               genomes: list[str]) -> dict:
    """P5: is the DNA/RNA difference here a statement about gene length?

    `results/dna_arm/` measured the same confound from the other side. A genome-level
    split alone cannot answer it, because DNA genomes carry longer genes, so the split is
    reported per tier AND inside one length band, where the length mixture is held
    roughly fixed and whatever is left is not length.
    """
    out: dict[str, dict] = {}
    by_genome: dict[str, list[str]] = collections.defaultdict(list)
    for query in queries:
        by_genome[SR.genome_of(query)].append(query)
    for tier in SR.TIERS:
        cell: dict[str, dict[str, int]] = collections.defaultdict(
            lambda: {"genomes": 0, "reached": 0})
        for genome in genomes:
            kind = type_of(types, genome.split()[0])
            gone = set(removed.get(tier, {}).get(genome, ()))
            hit = any(
                (lambda row: bool(row) and max(row.values()) >= threshold)(
                    {sf: b for sf, b in scores.get(q, {}).items() if sf not in gone})
                for q in by_genome.get(genome, ()))
            cell[kind]["genomes"] += 1
            cell[kind]["reached"] += int(hit)
        out[tier] = {k: {**v, "rate": round(v["reached"] / max(1, v["genomes"]), 4)}
                     for k, v in sorted(cell.items())}
    bands: dict[str, dict[str, dict[str, int]]] = collections.defaultdict(
        lambda: collections.defaultdict(lambda: {"asked": 0, "placed": 0}))
    for query, protein in queries.items():
        genome = SR.genome_of(query)
        kind = type_of(types, genome)
        gone = set(removed.get(BACKGROUND_TIER, {}).get(genome, ()))
        row = {sf: b for sf, b in scores.get(query, {}).items() if sf not in gone}
        band = SS.band_of(len(protein))
        bands[band][kind]["asked"] += 1
        if row and max(row.values()) >= threshold:
            bands[band][kind]["placed"] += 1
    return {
        "genomes_reached_per_tier": out,
        "genes_per_band_at_" + BACKGROUND_TIER: {
            band: {k: {**v, "rate": round(v["placed"] / max(1, v["asked"]), 4)}
                   for k, v in sorted(kinds.items())}
            for band, kinds in sorted(bands.items())},
        "label_is": "the GenBank LOCUS molecule word, 4 of 160 known wrong, carried "
                    "rather than fixed so the column stays comparable to "
                    "results/dna_arm/ and results/distant_range/",
    }


def background_length_bands(scores: dict[str, dict[str, float]],
                            background: dict[str, str],
                            gone_by_contig: dict[str, list[str]],
                            threshold: float) -> dict:
    """The background's rate per length band, which is the comparison that matters.

    The panel's rate is dominated by its long genes and the background's length
    distribution is not the panel's, so a pooled pair of rates compares two different
    mixtures of lengths. Bands are `structure_sort`'s own, so this reads against every
    length figure already in the archive.
    """
    bands: dict[str, dict[str, int]] = collections.defaultdict(
        lambda: {"asked": 0, "placed": 0})
    for query, protein in background.items():
        gone = set(gone_by_contig.get(SR.genome_of(query), ()))
        row = {sf: b for sf, b in scores.get(query, {}).items() if sf not in gone}
        band = SS.band_of(len(protein))
        bands[band]["asked"] += 1
        if row and max(row.values()) >= threshold:
            bands[band]["placed"] += 1
    return {k: {**v, "rate": round(v["placed"] / max(1, v["asked"]), 4)}
            for k, v in sorted(bands.items())}


def length_bands(scores: dict[str, dict[str, float]], queries: dict[str, str],
                 removed: dict, tier: str, threshold: float) -> dict:
    bands: dict[str, dict[str, int]] = collections.defaultdict(
        lambda: {"asked": 0, "placed": 0})
    for query, protein in queries.items():
        gone = set(removed.get(tier, {}).get(SR.genome_of(query), ()))
        row = {sf: b for sf, b in scores.get(query, {}).items() if sf not in gone}
        band = SS.band_of(len(protein))
        bands[band]["asked"] += 1
        if row and max(row.values()) >= threshold:
            bands[band]["placed"] += 1
    return {b: {**v, "fraction": round(v["placed"] / v["asked"], 4)}
            for b, v in sorted(bands.items())}


def harness_block(scores: dict, queries: dict, harness_rows: dict, threshold: float,
                  census: dict) -> dict:
    """`results/structure_sort/`'s own table, recomputed and compared row by row.

    A count that reproduces while the genes behind it move is a weaker fact than it looks,
    so the per-gene agreement and the bit differences are reported beside the count.
    """
    committed = sum(1 for r in harness_rows.values() if r["placed"] == "True")
    got, got_sfs, agree, disagree, bitdiff, sfdiff = 0, set(), 0, 0, 0, 0
    for query in queries:
        row = scores.get(query, {})
        best = max(row.items(), key=lambda kv: kv[1]) if row else (None, -math.inf)
        placed = best[1] >= threshold
        got += placed
        if placed:
            got_sfs.add(best[0])
        was = harness_rows[query]["placed"] == "True"
        agree += (placed == was)
        disagree += (placed != was)
        stated = harness_rows[query]["bits"]
        if stated:
            if abs(float(stated) - best[1]) > 0.01:
                bitdiff += 1
            if harness_rows[query]["superfamily"] != best[0]:
                sfdiff += 1
    exact = (got == committed and disagree == 0 and bitdiff == 0)
    return {
        "genes": len(queries),
        "committed_placed": committed,
        "recomputed_placed": got,
        "committed_superfamilies": len({r["superfamily"] for r in harness_rows.values()
                                        if r["placed"] == "True"}),
        "recomputed_superfamilies": len(got_sfs),
        "per_gene_agreement": agree,
        "per_gene_disagreement": disagree,
        "bit_scores_differing": bitdiff,
        "best_superfamily_differing": sfdiff,
        "library_rng": census["library"].get("library_rng"),
        "threshold": threshold,
        "reads": ("the stage reproduces its own committed table exactly: the same count, "
                  "the same genes and the same bit scores"
                  if exact else
                  "the count reproduces and the genes behind it do not entirely: see the "
                  "declaration's amendment 3, which names the two causes and measures both"
                  if got == committed else
                  "THE HARNESS DOES NOT REPRODUCE: no number from this run is readable "
                  "until this is chased (CLAUDE.md: when two instruments disagree about a "
                  "control, chase that before any result)"),
    }


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--work", type=Path, required=True)
    ap.add_argument("--removal", type=Path, required=True)
    ap.add_argument("--arms", default="tdi,aa,tdi_permuted")
    ap.add_argument("--panel-genomes", type=Path, required=True)
    ap.add_argument("--calls", type=Path,
                    default=Path("results/structure_sort/structure_calls_s1.tsv"))
    ap.add_argument("--harness-exact-work", type=Path, default=None,
                    help="the work directory of the harness arm run under the COMMITTED "
                         "stage's own conditions - its rng consumption order replayed and "
                         "its own ProstT5 weights - which is the arm that reproduces gene "
                         "for gene. The arm in --work runs under TOOLS.md's current pin "
                         "and the same dedicated rng as the panel, so it reproduces the "
                         "count and not every gene, and the difference between the two is "
                         "the measurement rather than a nuisance.")
    ap.add_argument("--panel-gb", type=Path, default=None,
                    help="the panel's GenBank records, for the DNA/RNA label (P5)")
    ap.add_argument("--fpr", type=float, default=SR.MATCHED_FPR)
    ap.add_argument("--seed", type=int, default=1)
    ap.add_argument("--table", type=Path, required=True)
    ap.add_argument("--out", type=Path, required=True)
    args = ap.parse_args(argv)

    started = time.time()
    removal = json.loads(args.removal.read_text())
    removed = json.loads((args.work / "removed.json").read_text())
    genomes = sorted(SS.read_fasta(args.panel_genomes))
    sets = load_sets(args.work, ["harness", "real", "null", "protnull", "background"])

    out: dict = {
        "question": "does a calibrated 3Di profile place a gene in a SCOPe superfamily "
                    "when every superfamily a translated search of that atlas can reach "
                    "has been removed -- the band results/distant_range/ measured as out "
                    "of range for the protein route",
        "panel": {"genomes": len(genomes),
                  "source": "results/distant_range/ panel, re-fetched by accession",
                  "query_sets": {k: {"queries": len(v),
                                     "residues": sum(map(len, v.values())),
                                     "median_aa": statistics.median(
                                         len(x) for x in v.values()) if v else None}
                                 for k, v in sets.items()}},
        "removal": {"census": removal["census"], "pairwise_arm": removal["pairwise_arm"],
                    "routes": [{k: r[k] for k in ("kind", "rows", "seconds")}
                               for r in removal["routes"]]},
        "the_two_cells": {
            "why": "81 of 160 genomes have a findable relative in the atlas at all; for "
                   "the other 79 the atlas never held one. At found_e3 both cells have "
                   "zero findable relatives, but they answer different questions: for the "
                   "81 the structural arm has to find a relative that was TAKEN AWAY, "
                   "which is the stronger test, and for the 79 there was never one to "
                   "take. Both are reported.",
            "genomes_with_a_findable_atlas_relative":
                removal["pairwise_arm"]["none"]["genomes_reached"],
            "genomes_with_none": len(genomes) - removal["pairwise_arm"]["none"]["genomes_reached"],
        },
        "arms": {},
    }

    harness_rows = {r["orf"]: r for r in csv.DictReader(args.calls.open(), delimiter="\t")}
    rows_for_table = []

    for arm in args.arms.split(","):
        # EACH TABLE COMES FROM ITS OWN MANIFEST, never from a glob over the work
        # directory. `scores_tdi*.tsv.gz` also matches `scores_tdi_permuted_*`, and it
        # did: the 3Di arm's threshold was briefly fitted on the PERMUTED arm's null
        # scores, which are higher, and the whole tier table then read zero. The
        # manifest records the table its own pass wrote, so reading the pair together
        # is the only form in which a table cannot be attributed to the wrong arm.
        manifests = sorted(
            m for m in args.work.glob(f"score_{arm}_s{args.seed}*.json")
            if json.loads(m.read_text())["search"]["arm"] == arm)
        tables = [Path(json.loads(m.read_text())["search"]["table"]) for m in manifests]
        if any(not t.exists() for t in tables):
            raise SystemExit(
                f"{arm}: a manifest names a score table that is not there "
                f"({[str(t) for t in tables if not t.exists()]})")
        if not tables or not manifests:
            out["arms"][arm] = {"ran": False,
                                "why": f"no scores_{arm}*.tsv.gz with a manifest beside "
                                       f"it in {args.work}; an arm that did not run is "
                                       f"recorded as absent, not as a zero"}
            continue
        scores: dict[str, dict[str, float]] = {}
        for part in tables:
            for query, row in SR.read_scores(part).items():
                scores.setdefault(query, {}).update(row)
        parts = [json.loads(m.read_text()) for m in manifests]
        census = dict(parts[0])
        census["search"] = dict(parts[0]["search"])
        census["search"]["rows"] = sum(p["search"]["rows"] for p in parts)
        census["search"]["queries"] = sum(p["search"]["queries"] for p in parts)
        census["search"]["seconds"] = round(
            sum(p["search"]["seconds"] for p in parts), 1)
        census["parts"] = [{"tag": p.get("tag", ""), "sets": p["sets"],
                            "queries": p["search"]["queries"],
                            "code_sha256": p["code_sha256"],
                            # The declaration's hash per pass, because an arm scored in
                            # several passes can straddle an amendment, and that is
                            # provenance whether or not it changed the scoring. Here it
                            # did not: amendment 4 changed the UNIT the scores are read
                            # at, which is why the full (query, family) rows are kept and
                            # the thresholds refitted rather than rescored.
                            "declaration_sha256": p.get("declaration_sha256"),
                            "threads": p["search"].get("threads"),
                            "library_rng": p["library"].get("library_rng")}
                           for p in parts]
        sizes = {p["library"]["superfamilies"] for p in parts}
        codes = {p["code_sha256"] for p in parts}
        if len(sizes) != 1:
            raise SystemExit(
                f"{arm}: its passes used libraries of {sorted(sizes)} superfamilies, so "
                f"their scores are not comparable and a merged table would be a mixture")
        if len(codes) != 1:
            raise SystemExit(
                f"{arm}: its passes ran different code ({sorted(codes)}). A mixture is "
                f"not a result (CLAUDE.md); re-run the parts on one version.")
        n_families = census["library"]["superfamilies"]
        nulls = {k: sets[k] for k in NULL_SETS if k in sets}
        thresholds = matched_thresholds(scores, nulls, n_families, args.fpr)
        # ONE threshold over BOTH nulls pooled, which is what makes 1e-3 resolvable at
        # all: 1,019 null queries give k=1, and the finest honest rate a pool of N
        # queries can express is 1/N. Taking the stricter of two separately fitted
        # thresholds would be fitting on the louder null alone and calling it a rate.
        pooled = []
        for proteins in nulls.values():
            pooled.extend(max(scores.get(q, {}).values(), default=-math.inf)
                          for q in sorted(proteins))
        matched, matched_resolvable = PA.threshold_at_fpr(
            np.array(pooled, dtype=float), args.fpr)
        # ROUNDING IS FOR THE PAGE, NOT FOR THE COMPARISON. Rounding the threshold up
        # by half a thousandth of a bit and then counting `>= threshold` drops the null
        # that defined it, so an arm whose matched rate is 1 of 1,019 reports 0 of 1,019
        # and the operating point stops being the thing it says it is. The exact value
        # does every comparison; the rounded one is reported.
        matched_exact = None if math.isinf(matched) else float(matched)
        matched = None if matched_exact is None else round(matched_exact, 3)
        imported = SR.IMPORTED[arm]

        entry: dict = {
            "ran": True,
            "library": census["library"],
            "search": {k: census["search"][k] for k in
                       ("rows", "queries", "superfamilies", "superfamilies_failed",
                        "seconds")},
            "passes": census["parts"],
            "thresholds": {
                "imported": imported,
                "imported_from": SR.IMPORTED_FROM,
                "matched_per_null": thresholds,
                "matched_used": matched,
                "matched_pooled_queries": len(pooled),
                "matched_fires": sum(1 for b in pooled if matched_exact is not None
                                     and b >= matched_exact),
                "matched_resolvable": bool(matched_resolvable),
                "matched_rule": "fitted at a matched per-QUERY false-positive rate over "
                                "both nulls pooled, which is the unit the decision is "
                                "made in and the only one 1e-3 is resolvable at",
            },
        }
        if arm == "tdi_permuted":
            # THE PERMUTED ARM IS READ AT `none` AND NOWHERE ELSE. Its families are
            # random sets of the same sizes, named `perm::...`, so a removal keyed on
            # real superfamily names takes nothing away from it -- and there is nothing
            # to take: the domains of a query's real relative are scattered across many
            # permuted families, so no tier of this experiment can be expressed on it.
            # Printing six identical tiers for it would have been six copies of one
            # number. What it controls is whether a placement is the atlas's GROUPING:
            # if a gene scores as high against random same-sized sets, the superfamily
            # label carries nothing.
            entry["tier_note"] = (
                "read at `none` only; a tier is a removal of real superfamilies and "
                "this arm has none")
        if "real" in sets and matched is not None:
            entry["tiers_at_matched"] = tier_table(
                scores, sets["real"], removed, matched_exact, genomes)
            entry["tiers_at_imported"] = tier_table(
                scores, sets["real"], removed, imported, genomes)
            entry["length_bands_found_e3_at_matched"] = length_bands(
                scores, sets["real"], removed, "found_e3", matched_exact)
            entry["length_bands_none_at_matched"] = length_bands(
                scores, sets["real"], removed, "none", matched_exact)
        if "background" in sets and matched is not None:
            # THE CONTROL GETS THE SAME REMOVAL AS THE TEST. Scored against the full
            # atlas while the panel had its relatives taken away, this arm would be
            # running under easier conditions than the thing it controls -- the exact
            # shape CLAUDE.md names, a control that moves with the test. So the
            # background's own contigs were put through the identical removal stage
            # (--stage removal_set, keyed by its own contigs: 202 of 269 have a findable
            # atlas relative) and each of its genes is read with ITS OWN found_e3 set
            # gone.
            bg = sets["background"]
            bg_removed = json.loads(
                (args.work / "removed_background.json").read_text())
            bg_gone = bg_removed[BACKGROUND_TIER]
            def _bg_row(query: str) -> dict[str, float]:
                gone = set(bg_gone.get(SR.genome_of(query), ()))
                return {sf: b for sf, b in scores.get(query, {}).items()
                        if sf not in gone}
            placed = {q: max(_bg_row(q).items(), key=lambda kv: kv[1])
                      for q in bg if _bg_row(q)}
            fired = {q: v for q, v in placed.items() if v[1] >= matched_exact}
            panel_sfs = set()
            if "tiers_at_matched" in entry:
                panel_sfs = set(entry["tiers_at_matched"]["found_e3"]["superfamilies"])
            entry["background"] = {
                "arm": "background_taxonomic >= 1500 nt, whole stratum, read at its "
                       "own " + BACKGROUND_TIER + " removal so that the control runs "
                       "under the same conditions as the test",
                "contigs_with_a_findable_atlas_relative": len(bg_gone),
                "superfamilies_removed_from_it": sum(
                    len(v) for v in bg_gone.values()),
                "genes_asked": len(bg),
                "genes_placed": len(fired),
                "rate": round(len(fired) / max(1, len(bg)), 5),
                "superfamilies": sorted({v[0] for v in fired.values()}),
                "superfamilies_shared_with_the_panel_found_e3": sorted(
                    panel_sfs & {v[0] for v in fired.values()}),
                "share_of_panel_superfamilies_that_also_fire_here": (
                    round(len(panel_sfs & {v[0] for v in fired.values()})
                          / len(panel_sfs), 4) if panel_sfs else None),
                "length_bands": background_length_bands(scores, bg, bg_gone, matched_exact),
                "what_it_cannot_say": "a contig Kraken2 placed outside Viruses is not "
                                      "established as non-viral, so this rate is an upper "
                                      "bound in both directions",
            }
        if arm == "tdi_permuted" and "real" in sets:
            # AND AT THE 3Di ARM'S OWN THRESHOLD, which is the comparison a reader wants:
            # each arm at its own matched rate answers "what does this arm place at 1e-3",
            # but the grouping control is sharper read at EQUAL stringency, because then
            # the only thing that differs between the two arms is whether the 1,245
            # families are SCOPe's superfamilies or random sets of the same sizes.
            tdi_matched = out["arms"].get("tdi", {}).get(
                "thresholds", {}).get("matched_used")
            if tdi_matched is not None:
                entry["at_the_3di_threshold"] = {
                    "threshold": tdi_matched,
                    "none": tier_table(scores, sets["real"], removed,
                                       float(tdi_matched), genomes)["none"],
                    "why": "the same bit score that reads 150 genes with SCOPe's "
                           "grouping, applied to random families of the same sizes",
                }
        if arm == "tdi_permuted":
            for key in ("tiers_at_matched", "tiers_at_imported"):
                if key in entry:
                    entry[key] = {"none": entry[key]["none"]}
        if "real" in sets and matched is not None:
            # THE TWO CELLS, counted rather than described. A genome whose atlas relative
            # was TAKEN AWAY and one that never had one both read "every findable
            # relative removed" at found_e3, and the first is the stronger test, so the
            # reach is reported separately for each. The genomes with a findable relative
            # are exactly the keys of the removal at this tier.
            had = set(removed[BACKGROUND_TIER])
            reached = set(tier_table(scores, sets["real"], removed, matched_exact,
                                     genomes)[BACKGROUND_TIER]["genomes_reached_list"])
            full = {g for g in genomes
                    if any(max((b for sf, b in scores.get(q, {}).items()
                                if sf not in set(removed[BACKGROUND_TIER].get(g, ()))),
                               default=-math.inf) >= matched_exact
                           for q in sets["real"] if SR.genome_of(q) == g)}
            entry["two_cells_at_" + BACKGROUND_TIER] = {
                "relative_removed": {"genomes": len(had),
                                     "reached": len(full & had)},
                "never_had_one": {"genomes": len(set(genomes) - had),
                                  "reached": len(full - had)},
                "truncated_list_agrees": len(reached & had) <= len(full & had),
                "why": "both cells have zero findable relatives at this tier; only the "
                       "first had one to lose",
            }
        if args.panel_gb and "real" in sets and matched is not None:
            entry["type_split"] = type_split(
                scores, sets["real"], removed, read_types(args.panel_gb),
                matched_exact, genomes)
        if "harness" in sets and arm == "tdi":
            entry["harness"] = harness_block(
                scores, sets["harness"], harness_rows, imported, census)
        if args.harness_exact_work and arm == "tdi":
            exact_table = args.harness_exact_work / "scores_tdi.tsv.gz"
            exact_faa = args.harness_exact_work / "harness.faa"
            manifest = args.harness_exact_work / f"score_{arm}_s{args.seed}.json"
            if exact_table.exists() and exact_faa.exists() and manifest.exists():
                entry["harness_exact"] = harness_block(
                    SR.read_scores(exact_table), SS.read_fasta(exact_faa),
                    harness_rows, imported, json.loads(manifest.read_text()))
                entry["harness_exact"]["conditions"] = (
                    "the committed stage's own conditions: its rng consumption order "
                    "replayed, and its own ProstT5 weights (foldseek release 9, "
                    "model.safetensors) rather than TOOLS.md's current pin")
        out["arms"][arm] = entry

        if "tiers_at_matched" in entry:
            for tier, cell in entry["tiers_at_matched"].items():
                rows_for_table.append({
                    "arm": arm, "tier": tier, "threshold": matched,
                    "genes_placed": cell["genes_placed"],
                    "genes_asked": cell["genes_asked"],
                    "genomes_reached": cell["genomes_reached"],
                    "genomes_asked": cell["genomes_asked"],
                    "distinct_superfamilies": len(cell["superfamilies"]),
                })

    if rows_for_table:
        with args.table.open("w") as handle:
            handle.write("\t".join(rows_for_table[0]) + "\n")
            for row in rows_for_table:
                handle.write("\t".join(str(row[k]) for k in rows_for_table[0]) + "\n")

    # THE LENGTH-MATCHED READ, which is the one that decides what a placement means.
    # Panel and background rates pooled compare two different length mixtures, and the
    # panel's genes are longer. Band by band is the comparison; the >400 aa band is
    # where both have enough genes to read.
    for arm, entry in out["arms"].items():
        if not entry.get("ran") or "background" not in entry:
            continue
        panel = entry.get("length_bands_found_e3_at_matched", {})
        bg = entry["background"].get("length_bands", {})
        entry["length_matched"] = {
            band: {
                "panel": f"{panel[band]['placed']}/{panel[band]['asked']}",
                "panel_rate": panel[band]["fraction"],
                "background": f"{bg[band]['placed']}/{bg[band]['asked']}"
                              if band in bg else None,
                "background_rate": bg[band]["rate"] if band in bg else None,
            }
            for band in sorted(panel)
        }
        entry["length_matched_why"] = (
            "both sides at the same threshold, both with their own found_e3 removal "
            "applied, bands from structure_sort. A panel rate above a background rate "
            "in the same band is the only form in which this experiment can say a "
            "placement carries anything viral; equal rates say it is fold recognition "
            "and nothing more.")

    out.update({
        "not_a_novelty_score": "every arm here is a search; a placement answers whether a "
                               "thing is already known and the tier beside it says what "
                               "was taken away, not how new the query is (SPEC 1.1)",
        "not_a_distance": "found_e3 is a removal, not a measured identity. Below the "
                          "pairwise floor there is no HSP to measure an identity from "
                          "(SPEC 11.18, 12.12)",
        "translator_bound": "every query token is predicted. ProstT5 agrees with observed "
                            "3Di at 0.47 per residue on viral chains against 0.64 on "
                            "bacterial ones (cognate 9f), which bounds the viral end of "
                            "every number here",
        "cap_bound": "five longest ORFs per genome, so every genome-level figure is a "
                     "LOWER bound; the cap drops short ORFs, which are the ones that "
                     "place least",
        "declaration_sha256": provenance._sha(
            Path(__file__).resolve().parent / "structure_range.json")[:16],
        "seed": args.seed,
        **provenance.provenance(__file__),
        "seconds": round(time.time() - started, 1),
    })
    args.out.write_text(json.dumps(out, indent=1))
    brief = {arm: {k: v for k, v in e.items() if k in ("harness", "thresholds")}
             for arm, e in out["arms"].items()}
    print(json.dumps(brief, indent=1)[:3000])
    return 0


if __name__ == "__main__":
    sys.exit(main())
