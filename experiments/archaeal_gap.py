"""The archaeal acquisition arm: does adding INSDC archaeal-virus proteins recover genomes?

READ `experiments/archaeal_gap.json` FIRST - the pre-declaration, with six predictions and
four refusal conditions, committed before any search here ran.

WHAT THIS SCRIPT IS AND IS NOT. It computes NO metric of its own. The axis, the tiers, the
leak census, the region contest, the subject witness and the retention bins are
`distant_range.py`'s and are called, not re-typed: a second spelling of the retention rule is
how two scripts come to disagree about what a denominator was, and `experiments/SHARED.md`
records what that has already cost this repo twice. What this script adds is three things
`distant_range.py` has no business knowing about:

1. **The two arms.** One search against the union index, then the baseline arm derived by
   DISCARDING the added subjects from the hit rows. That is the same hit-filter mechanism the
   identity tiers already use and it is valid for the same reason - every search ran
   `--max-target-seqs 0` - so `distant_range verify` can check it the same way. Running the
   baseline as a second search would cost twice the compute and still not be matched: the
   committed `results/distant_range/` numbers come from another container, and a provenance
   change forces a re-run, so quoting them as the baseline is exactly what this repo's own
   convention forbids.
2. **The protein-to-family map over the union index**, built from the release's own gpff plus
   the addition's own NCBI lineages, in one vocabulary. `family_filter` holds a family out by
   name; two naming authorities in one map would hold a family out under one spelling and
   leave it under the other, which removes less than it claims in the direction that flatters
   hapax.
3. **The archaeal column**, from ICTV VMR MSL41's `Host source`. `results/distant_range/`
   says it makes no statement about hosts; this adds a host-derived column over that panel to
   choose material and still claims nothing about what any record infects.

WHY A HOST COLUMN AND NOT A FAMILY LIST. 82 of ICTV MSL41's 427 families are archaeal-host
and 16 of them are in the panel - one genome each, because the panel takes one genome per
family. So the archaeal denominator is 16 and every percentage over it carries that n and
the removal instrument's +-1-genome jitter. A 16-genome denominator supports no significance
claim and none is made here.
"""
from __future__ import annotations

import argparse
import gzip
import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))

import provenance
from distant_range import (OPERATING_BITSCORE, TIERS, hapax_calls, panel_rows,
                           tier_filters)
from distant_range_panel import family_of

DECLARATION = Path(__file__).resolve().parent / "archaeal_gap.json"

#: The arms, by the name their hit tables carry.
ARMS = ("panel", "background", "background_long",
        "shuffled_s1", "shuffled_s2", "shuffled_s3", "shuffled_s4", "shuffled_s5")


# --------------------------------------------------------------- the family map

def gpff_family_map(gpff: Path) -> dict[str, str]:
    """index protein accession -> ICTV family, from the release's own GenPept flat file.

    The family is the `-viridae` token of the record's ORGANISM lineage, the same rule
    `distant_range_panel.family_of` applies to the genomic gbff, so the panel's family labels
    and the index's come from one authority. A record the lineage does not place at family
    rank gets "", which `distant_range.genome_of_protein` treats as "not a family" and never
    as one - it stays in every family-held-out index, so the holdout removes LESS than it
    claims. That direction flatters hapax and is recorded rather than corrected, exactly as
    `distant_range.py` records it.
    """
    out: dict[str, str] = {}
    acc: str | None = None
    lineage_lines: list[str] = []
    in_lineage = False
    with gzip.open(gpff, "rt") as fh:
        for line in fh:
            if line.startswith("VERSION"):
                parts = line.split()
                acc = parts[1] if len(parts) > 1 else None
            elif line.startswith("  ORGANISM"):
                lineage_lines = []
                in_lineage = True
            elif in_lineage:
                if line.startswith(" ") and not line.startswith("REFERENCE") \
                        and not line[:12].strip():
                    lineage_lines.append(line.strip())
                else:
                    in_lineage = False
                    if acc:
                        fam = family_of(" ".join(lineage_lines)) or ""
                        out[acc] = fam
                        out.setdefault(acc.split(".")[0], fam)
                    lineage_lines = []
            elif line.startswith("//"):
                acc = None
    if not out:
        raise SystemExit(f"{gpff} yielded no accession; a family map that places nothing "
                         f"makes the family holdout a holdout that removes nothing")
    return out


# --------------------------------------------------------------- the archaeal column

def archaeal_families(vmr_xlsx: Path) -> set[str]:
    import pandas as pd

    frame = pd.read_excel(vmr_xlsx, sheet_name="VMR MSL41")
    hosts = frame["Host source"].astype(str)
    return {str(f) for f in frame.loc[hosts.str.contains("archaea", case=False), "Family"]
            if str(f) not in ("nan", "")}


def cmd_familymap(args: argparse.Namespace) -> None:
    index_map = gpff_family_map(args.gpff)
    addition = json.loads(args.addition_family.read_text()) if args.addition_family else {}
    clash = [a for a in addition if a in index_map and index_map[a] != addition[a]]
    merged = dict(index_map)
    merged.update(addition)
    placed = sum(1 for v in merged.values() if v)
    args.out.parent.mkdir(parents=True, exist_ok=True)
    args.out.write_text(json.dumps(merged, indent=0, sort_keys=True) + "\n")
    census = {
        "index_accessions": len(index_map),
        "addition_accessions": len(addition),
        "merged_accessions": len(merged),
        "placed_at_family_rank": placed,
        "unplaced_at_family_rank": len(merged) - placed,
        "accessions_the_two_sources_label_differently": len(clash),
        "examples_of_disagreement": sorted(clash)[:5],
        "why_that_matters": (
            "family_filter holds a family out BY NAME. An accession the gpff and NCBI place "
            "in different families would be removed under one spelling and left under the "
            "other, so the count is reported rather than assumed to be zero."),
    }
    (args.out.parent / "familymap_census.json").write_text(json.dumps(census, indent=2) + "\n")
    print(json.dumps(census, indent=2))


# --------------------------------------------------------------- the two arms

def cmd_split(args: argparse.Namespace) -> None:
    """Write the baseline arm's hit tables: the union tables minus the added subjects.

    A row is dropped when its SUBJECT is one of the added proteins. Nothing else changes -
    same query, same search, same columns - so the two arms differ in exactly the index
    content under test and in nothing else about the machine, the release or the code.
    """
    added = {l.strip() for l in args.added_accessions.open() if l.strip()}
    added |= {a.split(".")[0] for a in added}
    if not added:
        raise SystemExit(f"{args.added_accessions} lists no accession, so the baseline arm "
                         f"would be the union arm and the comparison would read zero")
    args.out.mkdir(parents=True, exist_ok=True)
    census: dict[str, dict] = {}
    for path in args.hits:
        name = path.name
        kept = dropped = 0
        with path.open() as fh, (args.out / name).open("w") as out:
            for line in fh:
                sseqid = line.split("\t", 2)[1] if "\t" in line else ""
                if sseqid in added or sseqid.split(".")[0] in added:
                    dropped += 1
                    continue
                out.write(line)
                kept += 1
        census[name] = {"rows_kept": kept, "rows_dropped_as_added_subject": dropped,
                        "percent_dropped": round(100.0 * dropped / max(1, kept + dropped), 4)}
    manifest = {
        "script": "experiments/archaeal_gap.py split",
        **provenance.provenance(__file__),
        "seed": args.seed,
        "declaration_sha256": provenance._sha(DECLARATION),
        "added_subjects": len([a for a in added if "." in a]),
        "why_a_filter_and_not_a_second_search": (
            "The same mechanism the identity tiers use, valid for the same reason: every "
            "search ran --max-target-seqs 0, so discarding a subject's rows gives the same "
            "best-surviving-bitscore as an index without it. `distant_range verify` checks "
            "it against a real rebuild rather than asserting it."),
        "per_table": census,
    }
    (args.out / "split_manifest.json").write_text(json.dumps(manifest, indent=2) + "\n")
    print(json.dumps(census, indent=2))


def cmd_verify(args: argparse.Namespace) -> None:
    """Rebuild the RefSeq-only index FOR REAL and assert the arm filter gives the same calls.

    THE CHECK THE DECLARATION PROMISED, and the counterpart of
    `distant_range.verify_filter_equals_rebuild`. That function checks the TIER filter; this
    one checks the ARM filter, which is the mechanism this experiment adds. The claim under
    test: discarding the rows whose subject is an added protein equals searching an index
    that never held them. It is true only because the union search ran
    `--max-target-seqs 0`; with a truncated top-N it is false, silently, and in the direction
    that flatters the ADDITION - a pre-existing relative the truncated union search dropped
    in favour of an added one would read as "the addition recovered this genome" when the
    baseline index had it all along.

    The rebuilt side is a real DIAMOND database over the RefSeq-only FASTA, searched again;
    the filtered side must read the UNION search's own table, because comparing the rebuild
    with itself is a control that cannot fail.
    """
    import subprocess

    import search_hits

    args.work.mkdir(parents=True, exist_ok=True)
    db = args.work / "refseq_only"
    subprocess.run([args.diamond, "makedb", "--in", str(args.refseq_only_faa), "-d", str(db),
                    "--quiet"], check=True)
    hits = args.work / "genomes_vs_refseq_only.tsv"
    if not hits.exists() or hits.stat().st_size == 0:
        subprocess.run([args.diamond, "blastx", "-q", str(args.genomes_fa), "-d", str(db),
                        "-o", str(hits), "--sensitive", "--max-target-seqs", "0",
                        "--evalue", "10", "-p", str(args.threads), "--quiet",
                        *search_hits.outfmt_args(diamond=True)], check=True)

    added = {l.strip() for l in args.added_accessions.open() if l.strip()}
    added |= {a.split(".")[0] for a in added}
    gate = None if not args.gate else search_hits.SIGNIFICANCE_EVALUE
    rebuilt = hapax_calls(hits, set(), {}, None, OPERATING_BITSCORE, gate)
    filtered = hapax_calls(args.union_genome_hits, added, {}, None, OPERATING_BITSCORE, gate)
    only_rebuilt = sorted(set(rebuilt) - set(filtered))
    only_filtered = sorted(set(filtered) - set(rebuilt))

    # And the same question one level deeper: the two arms must also agree genome by genome
    # on the TIERS, because every retention cell is read at a tier rather than at `none`.
    per_tier = {}
    tiers_rebuilt = tier_filters(args.refseq_only_panel_hits, hits)
    tiers_filtered = tier_filters(args.refseq_only_panel_hits, args.union_genome_hits)
    for tier in TIERS:
        rb = hapax_calls(hits, tiers_rebuilt[tier], {}, None, OPERATING_BITSCORE, gate)
        fl = hapax_calls(args.union_genome_hits, tiers_filtered[tier] | added, {}, None,
                         OPERATING_BITSCORE, gate)
        per_tier[tier] = {"calls_rebuilt": len(rb), "calls_filtered": len(fl),
                          "only_in_rebuilt": sorted(set(rb) - set(fl))[:10],
                          "only_in_filtered": sorted(set(fl) - set(rb))[:10],
                          "agree": set(rb) == set(fl)}

    out = {
        "what_is_checked": ("the ARM filter: discarding rows whose subject is an added "
                            "protein, against a real RefSeq-only index searched again"),
        "significance_gate": "E<1e-5" if args.gate else "none, as classify_contigs.py applies",
        "none_tier": {"calls_rebuilt": len(rebuilt), "calls_filtered": len(filtered),
                      "only_in_rebuilt": only_rebuilt[:20],
                      "only_in_filtered": only_filtered[:20],
                      "agree": not only_rebuilt and not only_filtered},
        "per_tier": per_tier,
        "agree_everywhere": (not only_rebuilt and not only_filtered
                             and all(v["agree"] for v in per_tier.values())),
    }
    manifest = {
        "script": "experiments/archaeal_gap.py verify",
        **provenance.provenance(__file__),
        "seed": args.seed,
        "declaration_sha256": provenance._sha(DECLARATION),
        "diamond": args.diamond,
        "refseq_only_faa_sha256": provenance._sha(args.refseq_only_faa),
        **out,
    }
    (args.out).parent.mkdir(parents=True, exist_ok=True)
    args.out.write_text(json.dumps(manifest, indent=2) + "\n")
    print(json.dumps(out, indent=2))
    if not out["agree_everywhere"]:
        raise SystemExit(
            "the arm filter and the real rebuild DISAGREE, so discarding the added "
            "subjects' rows is not equivalent to an index without them and no number from "
            "either arm is reported")


# --------------------------------------------------------------- the comparison

def _calls(cascade: dict, tier: str) -> set[str]:
    return set(cascade[tier]["arms"]["panel"]["calls"])


def _bare_missed(hapax_json: dict, tier: str) -> set[str]:
    missed: set[str] = set()
    for band, cell in hapax_json["no_gate_classify_contigs"][tier]["all"].items():
        if isinstance(cell, dict) and "missed" in cell:
            missed |= set(cell["missed"])
    return missed


def cmd_compare(args: argparse.Namespace) -> None:
    rows = panel_rows()
    meta = {(r.get("versioned_accession") or r["accession"]): r for r in rows}
    arch_fams = archaeal_families(args.vmr)
    archaeal = {g for g, r in meta.items() if r["family"] in arch_fams}
    if not archaeal:
        raise SystemExit("no panel genome is in an archaeal-host family; the column this "
                         "experiment is about would be empty")

    base = {"cascade": json.loads((args.refseq_only / "cascade.json").read_text()),
            "hapax": json.loads((args.refseq_only / "hapax.json").read_text()),
            "axis": json.loads((args.refseq_only / "axis.json").read_text())}
    plus = {"cascade": json.loads((args.union / "cascade.json").read_text()),
            "hapax": json.loads((args.union / "hapax.json").read_text()),
            "axis": json.loads((args.union / "axis.json").read_text())}

    tiers = [t for t in list(TIERS) + ["family_holdout"] if t in base["cascade"]]
    per_tier: dict[str, dict] = {}
    for tier in tiers:
        cb, cp = _calls(base["cascade"], tier), _calls(plus["cascade"], tier)
        bb, bp = _bare_missed(base["hapax"], tier), _bare_missed(plus["hapax"], tier)
        cell: dict = {}
        for label, members in (("all", set(meta)), ("archaeal", archaeal),
                              ("non_archaeal", set(meta) - archaeal),
                              ("DNA", {g for g, r in meta.items() if r["kind"] == "DNA"}),
                              ("RNA", {g for g, r in meta.items() if r["kind"] == "RNA"}),
                              ("archaeal_DNA", {g for g in archaeal
                                                if meta[g]["kind"] == "DNA"})):
            if not members:
                continue
            cell[label] = {
                "n": len(members),
                "shipped_cascade_called_refseq_only": len(cb & members),
                "shipped_cascade_called_union": len(cp & members),
                "delta_genomes": len(cp & members) - len(cb & members),
                "recovered": sorted((cp - cb) & members),
                "lost": sorted((cb - cp) & members),
                "bare_tier_missed_refseq_only": len(bb & members),
                "bare_tier_missed_union": len(bp & members),
                "bare_tier_recovered": sorted((bb - bp) & members),
                "bare_tier_lost": sorted((bp - bb) & members),
            }
        per_tier[tier] = cell

    # The false-call side, from the same runs. A wider viral index can only give background
    # more viral subjects to hit, so the direction is up and the size is the question.
    background: dict[str, dict] = {}
    for tier in tiers:
        entry: dict[str, dict] = {}
        for arm in ("background", "background_long"):
            key = {"background": "background_taxonomic",
                   "background_long": "background_long"}[arm]
            out = {}
            for label, src in (("refseq_only", base), ("union", plus)):
                a = src["cascade"][tier]["arms"][key]
                w = a.get("after_subject_witness", {})
                out[label] = {
                    "asked": a["after_region_contest"]["asked"],
                    "called_after_region_contest": a["after_region_contest"]["called_after"],
                    "called_after_subject_witness": w.get("called"),
                    "witness_applied": w.get("applied"),
                    "percent": w.get("rate_over_asked_percent"),
                }
            entry[key] = out
        nulls = {}
        for label, src in (("refseq_only", base), ("union", plus)):
            nulls[label] = {f"s{s}": len(src["cascade"][tier]["arms"][f"shuffled_s{s}"]
                                         ["calls"]) for s in range(1, 6)}
        entry["shuffled_null_calls"] = nulls
        background[tier] = entry

    declared = json.loads(DECLARATION.read_text())["predictions"]
    loki = ("NC_074644.1", "NC_076993.1")
    verdict = {
        "P1": {
            "claim": declared["P1"],
            "recovered_at_id35_bare_tier": sorted(
                set(per_tier["id35"]["all"]["bare_tier_recovered"]) & set(loki))
            if "id35" in per_tier else [],
            "held": bool(set(per_tier.get("id35", {}).get("all", {})
                             .get("bare_tier_recovered", [])) & set(loki)),
        },
        "P2": {
            "claim": declared["P2"],
            "clavavirus_recovered_anywhere": sorted(
                t for t in tiers
                if "NC_043030.1" in per_tier[t]["all"]["bare_tier_recovered"]
                or "NC_043030.1" in per_tier[t]["all"]["recovered"]),
        },
        "P3": {
            "claim": declared["P3"],
            "fervens_recovered_anywhere": sorted(
                t for t in tiers if "NC_074641.1" in per_tier[t]["all"]["recovered"]),
        },
        "P5": {
            "claim": declared["P5"],
            "rna_delta_by_tier": {t: per_tier[t]["RNA"]["delta_genomes"] for t in tiers},
            "dna_delta_by_tier": {t: per_tier[t]["DNA"]["delta_genomes"] for t in tiers},
        },
        "P6": {
            "claim": declared["P6"],
            "delta_by_tier": {t: per_tier[t]["all"]["delta_genomes"] for t in tiers},
        },
    }

    args.out.mkdir(parents=True, exist_ok=True)
    report = {
        "archaeal_panel_genomes": sorted(archaeal),
        "archaeal_denominator": len(archaeal),
        "per_tier": per_tier,
        "false_calls": background,
        "predictions": verdict,
        "what_this_does_not_claim": [
            "Nothing here scores novelty with a search. A retention figure says whether the "
            "tool RECOGNISES a genome at a distance.",
            "No statement about hosts. The archaeal column chooses material; it claims "
            "nothing about what any record infects or about human risk.",
            "Competitors are not re-run and are unchanged by this. Enlarging hapax's index "
            "widens the asymmetry declared in experiments/public_benchmarks.json.",
            "n=16 on every archaeal cell, with the removal instrument's +-1-genome jitter. "
            "No significance claim is made over 16 genomes.",
        ],
    }
    (args.out / "compare.json").write_text(json.dumps(report, indent=2) + "\n")
    manifest = {
        "script": "experiments/archaeal_gap.py compare",
        **provenance.provenance(__file__),
        "seed": args.seed,
        "declaration_sha256": provenance._sha(DECLARATION),
        "vmr_sha256": provenance._sha(args.vmr),
        "arms": {"refseq_only": str(args.refseq_only), "union": str(args.union)},
    }
    (args.out / "compare_manifest.json").write_text(json.dumps(manifest, indent=2) + "\n")
    print(json.dumps({"archaeal_denominator": len(archaeal),
                      "delta_by_tier": verdict["P6"]["delta_by_tier"],
                      "predictions": {k: v for k, v in verdict.items() if k != "P5"}},
                     indent=2))


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    sub = ap.add_subparsers(dest="cmd", required=True)

    f = sub.add_parser("familymap", help="protein accession -> family over the union index")
    f.add_argument("--gpff", type=Path, required=True,
                   help="viral.1.protein.gpff.gz from the same release as the index")
    f.add_argument("--addition-family", type=Path,
                   help="archaeal_addition_family.json from archaeal_addition.py")
    f.add_argument("--out", type=Path, required=True)
    f.add_argument("--seed", type=int, default=1)
    f.set_defaults(func=cmd_familymap)

    s = sub.add_parser("split", help="derive the RefSeq-only arm's hit tables")
    s.add_argument("--hits", type=Path, nargs="+", required=True)
    s.add_argument("--added-accessions", type=Path, required=True)
    s.add_argument("--out", type=Path, required=True)
    s.add_argument("--seed", type=int, default=1)
    s.set_defaults(func=cmd_split)

    v = sub.add_parser("verify", help="the arm filter against a real RefSeq-only rebuild")
    v.add_argument("--refseq-only-faa", type=Path, required=True)
    v.add_argument("--genomes-fa", type=Path, required=True)
    v.add_argument("--union-genome-hits", type=Path, required=True)
    v.add_argument("--refseq-only-panel-hits", type=Path, required=True)
    v.add_argument("--added-accessions", type=Path, required=True)
    v.add_argument("--work", type=Path, required=True)
    v.add_argument("--diamond", default="diamond")
    v.add_argument("--threads", type=int, default=4)
    v.add_argument("--gate", action="store_true")
    v.add_argument("--out", type=Path, required=True)
    v.add_argument("--seed", type=int, default=1)
    v.set_defaults(func=cmd_verify)

    c = sub.add_parser("compare", help="the two arms, per tier, DNA and RNA separately")
    c.add_argument("--refseq-only", type=Path, required=True,
                   help="the baseline arm's distant_range output directory")
    c.add_argument("--union", type=Path, required=True)
    c.add_argument("--vmr", type=Path, required=True)
    c.add_argument("--out", type=Path, required=True)
    c.add_argument("--seed", type=int, default=1)
    c.set_defaults(func=cmd_compare)

    args = ap.parse_args()
    args.func(args)


if __name__ == "__main__":
    main()
