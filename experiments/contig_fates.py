#!/usr/bin/env python3
"""One exclusive fate for every contig of the production assembly, and one cause for
every contig in the residue.

WHY THIS EXISTS. Every other result in this tree reports a fraction of a different
denominator -- read pairs, identified contigs, genes asked, the pile before or after its
redefinition -- so no committed file said what happens to all 45,180 contigs of
`results/prod_SRR34217566/`, and the shipped report quoted a pile size that
`results/redefine_pile/` had already replaced. Two partitions are derived here, both
mutually exclusive and both asserted to sum to their own total:

  - the FATE of each of the 45,180 contigs: what the pipeline finally did with it;
  - the CAUSE for each of the 11,491 residue contigs: how far the pipeline got before it
    ran out of instrument, which is the question "why is this one unidentified".

NOTHING IS RE-RUN AND NOTHING IS RE-SEARCHED. Every membership below is read out of a
committed file, and the one quantity that used to be arithmetic -- the slice the run's own
Swiss-Prot index would have named had `prepare.py` handed it over (PROVENANCE debt 7) -- is
now counted directly from `redefine_pile/newly_identified_s1.tsv`, one row per contig, and
checked to be disjoint from both of the other two sets.

THE PRIORITY ORDER IS A DECLARED RULE, not a property of the data. A contig can carry a
viral protein hit and an rRNA match and a Kraken2 name at once: 2,992 of the 20,738
identified contigs carry two routes and 13 carry three. So the fate is the HIGHEST route
in a stated order -- a shipped viral call first, because that is the output class the tool
exists for, then a refused viral hit, then any other name -- and the overlaps are reported
beside the partition rather than hidden inside it.

WHAT A CATEGORY IS NOT. None of these counts is a novelty score (SPEC §11.1): every one of
them is an identification statement or the absence of one, and `nothing reached it` means
no instrument in this cascade named it, never that it is new. Nor is the residue cause an
accuracy: there is no independent label for any of these contigs, so each cause is a count
at the operating point its own stage declares.

THE SEED IS A LABEL HERE. Every input is committed and every rule is a set operation, so
this script is deterministic; `--seed` is recorded so the manifest reads like every other
one in the tree, and it names the seed of the upstream directories that have one (all of
which committed seed 1 only).
"""

from __future__ import annotations

import argparse
import collections
import csv
import json
import re
import statistics
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))

import provenance

#: The whole-library assembly this partition is of, from the run's own assembly record.
#: Both are asserted rather than counted from the FASTA, and the base total is the check
#: that matters: the lengths this script reads come from two different committed files (a
#: row dump for the pile, the evidence table for everything named), and their sum landing
#: on the assembly's own base count is what says neither file was read with the wrong key.
TOTAL_CONTIGS = 45_180
TOTAL_BASES = 25_843_777

#: The mobile-element word list, read off a Pfam family DESCRIPTION rather than off a
#: subject title. `experiments/tool_adjudication.py` applies the same shape test to the
#: named calls; here it runs over the residue's placed families, which is the only place
#: in the residue where a description exists at all. Non-exhaustive by construction, so
#: it is reported as a floor and never as a share of the residue.
MOBILE = re.compile(
    r"transposase|transposon|insertion sequence|\bIS\d|integrase|recombinase"
    r"|relaxase|conjugat|plasmid|mobilis|mobiliz",
    re.IGNORECASE,
)

#: Bars for the two low-complexity channels `results/unknown_census/` computed per contig.
#: Both are stated here because a census with no bar is unreadable, and both are met by
#: almost nothing -- which is the finding, not a disappointment.
DUP16_BAR = 0.50
TANDEM_IDENTITY_BAR = 0.80

#: The shortest contig that can carry the gene the family sort asks for: 60 residues plus
#: a stop, as nucleotides. Below this a contig is too short for the instrument by
#: arithmetic rather than by measurement.
MIN_NT_FOR_A_GENE = 60 * 3 + 3


def _rows(path: Path, **kw):
    if not path.exists():
        raise SystemExit(f"{path} is not in this tree; nothing here is re-derived, so "
                         f"there is no fallback for a missing committed input")
    with path.open() as fh:
        yield from csv.DictReader(fh, delimiter="\t", **kw)


def _names(path: Path) -> set[str]:
    if not path.exists():
        raise SystemExit(f"{path} is not in this tree")
    return {line.strip() for line in path.read_text().splitlines()
            if line.strip() and not line.startswith("#")}


def _f(value: str):
    """A blank cell is a measurement that was not taken, which is not a zero."""
    try:
        return float(value)
    except (TypeError, ValueError):
        return None


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--root", type=Path, default=Path("."),
                    help="repository root holding results/")
    ap.add_argument("--out", type=Path, default=Path("results/contig_fates/contig_fates_s1.json"))
    ap.add_argument("--table", type=Path,
                    default=Path("results/contig_fates/contig_fates_s1.tsv"),
                    help="one row per contig: its fate and, in the residue, its cause")
    ap.add_argument("--seed", type=int, default=1)
    args = ap.parse_args()
    R = args.root

    run = R / "results/prod_SRR34217566/run_s1"
    split = json.loads((run / "contig_identification.json").read_text())
    if (split["contigs"], split["bases"]) != (TOTAL_CONTIGS, TOTAL_BASES):
        raise SystemExit("the run's own assembly census is not the one this script "
                         "asserts; the constants and the run have diverged")

    # ---------------------------------------------------------------- tier 1, what it named
    routes: dict[str, set[str]] = collections.defaultdict(set)
    indexes: dict[str, set[str]] = collections.defaultdict(set)
    for row in _rows(run / "removal_evidence.tsv"):
        routes[row["contig"]].add(row["route"])
        indexes[row["contig"]].add(row["index"])
    identified = set(routes)
    viral_hit = {c for c, r in routes.items() if "protein" in r}

    # The shipped call set, as the committed list rather than as a subtraction. The gates
    # ran on 5,795 contigs where the evidence table holds 5,804 with a viral hit at the
    # same bitscore, so "refused" below is a difference between two censuses that do not
    # line up, and the nine are named.
    shipped = _names(R / "results/tool_adjudication/hapax_shipped_calls.txt")
    gate_census = _gate_census(R)
    if not shipped <= viral_hit:
        raise SystemExit("the committed shipped-call list is not a subset of the contigs "
                         "with a viral protein hit; one of the two files has moved")

    # ----------------------------------------------- the pile as the run left it, and after
    old_pile = {}
    with (run / "contigs.jsonl").open() as fh:
        for line in fh:
            d = json.loads(line)
            old_pile[d["contig"]] = d["length"]
    pile = _names(R / "results/redefine_pile/pile_after_s1.txt")
    sprot_named = {row["contig"]
                   for row in _rows(R / "results/redefine_pile/newly_identified_s1.tsv")}

    # The three sets must tile the assembly exactly. This is the check that makes the
    # Swiss-Prot slice a measurement: it is counted from its own file and then shown to be
    # disjoint from the other two and to complete the old pile.
    if sprot_named & identified or sprot_named & pile:
        raise SystemExit("the Swiss-Prot slice overlaps a set it must be disjoint from")
    if set(old_pile) != sprot_named | pile:
        raise SystemExit("the re-derived pile and the Swiss-Prot slice do not tile the "
                         "pile the run committed")
    if len(identified) + len(old_pile) != TOTAL_CONTIGS:
        raise SystemExit(f"{len(identified)} + {len(old_pile)} is not {TOTAL_CONTIGS}")

    length = dict(old_pile)
    for row in _rows(run / "removal_evidence.tsv"):
        length.setdefault(row["contig"], int(row["contig_nt"]))

    # --------------------------------------------------------- the residue, cause by cause
    genes: dict[str, list[dict]] = collections.defaultdict(list)
    for row in _rows(R / "results/family_floor/family_calls_s1.tsv"):
        genes[row["contig"]].append(row)

    def raw_call(row: dict) -> bool:
        """Either arm, before any band control: the profile at Pfam's gathering cutoff or
        the pairwise search at its own significance floor."""
        return row["placed_at_gathering"] == "True" or row["relative_significant"] == "True"

    placed = {c for c, rs in genes.items()
              if any(r["placed_band_calibrated"] == "True" for r in rs)}
    any_raw = {c for c, rs in genes.items() if any(raw_call(r) for r in rs)}
    if not placed <= any_raw:
        raise SystemExit("a calibrated call with no raw call behind it")
    raw_only = any_raw - placed
    uncalibrated = {c for c in raw_only
                    if any(raw_call(r) and r["aa_band"] == "401+" for r in genes[c])}
    withdrawn = raw_only - uncalibrated

    structural = set()
    struct_asked = set()
    for row in _rows(R / "results/structure_sort/structure_calls_s1.tsv"):
        contig = row["orf"].rsplit("__orf", 1)[0]
        struct_asked.add(contig)
        if row["placed"] == "True":
            structural.add(contig)
    structural_only = structural - placed - raw_only

    no_gene = pile - set(genes)
    nothing = pile - placed - raw_only - structural_only - no_gene

    residue_causes = [
        ("curated family placed over its own band's null", sorted(placed)),
        ("structural superfamily placed, no family", sorted(structural_only)),
        ("raw family call withdrawn by its band's null", sorted(withdrawn)),
        ("raw family call only in the uncalibrated 401+ aa band", sorted(uncalibrated)),
        ("gene asked, nothing reached it", sorted(nothing)),
        ("no gene of 60 aa or more was called, so nothing was searched", sorted(no_gene)),
    ]
    if sum(len(v) for _, v in residue_causes) != len(pile):
        raise SystemExit("the residue causes do not sum to the pile")

    fates = [
        ("reported as a viral call", sorted(shipped)),
        ("viral protein hit, refused by the false-call gates",
         sorted(viral_hit - shipped)),
        ("named cellular, ribosomal or taxonomic background",
         sorted(identified - viral_hit)),
        ("named by the protein index the run never opened", sorted(sprot_named)),
        ("residue: curated family placed", sorted(placed)),
        ("residue: structural superfamily placed only", sorted(structural_only)),
        ("residue: a raw call its own control could not keep", sorted(withdrawn | uncalibrated)),
        ("residue: nothing reached it", sorted(nothing | no_gene)),
    ]
    if sum(len(v) for _, v in fates) != TOTAL_CONTIGS:
        raise SystemExit(f"the fates sum to {sum(len(v) for _, v in fates)}, not "
                         f"{TOTAL_CONTIGS}")
    if sum(length[c] for _, m in fates for c in m) != TOTAL_BASES:
        raise SystemExit(
            f"the fates cover {sum(length[c] for _, m in fates for c in m):,} bases, not "
            f"the assembly's {TOTAL_BASES:,}: a length has been read with the wrong key")
    seen: set[str] = set()
    for _, members in fates:
        if seen & set(members):
            raise SystemExit("the fates are not exclusive")
        seen |= set(members)

    # ------------------------------------------------- the sub-censuses, each on its own set
    per_contig = {row["contig"]: row
                  for row in _rows(R / "results/unknown_census/per_contig_s1.tsv")}

    def band(nt: int) -> str:
        for edge, name in ((300, "<=299"), (500, "300-499"), (750, "500-749"),
                           (1000, "750-999"), (2000, "1000-1999")):
            if nt < edge:
                return name
        return "2000+"

    def length_bands(members) -> dict:
        out = collections.Counter(band(length[c]) for c in members)
        return {k: out[k] for k in ("<=299", "300-499", "500-749", "750-999",
                                    "1000-1999", "2000+")}

    dup = [(_f(r["kmer16_duplicate_frac"]), c) for c, r in per_contig.items()]
    tandem = [(_f(r["tandem_identity"]), c) for c, r in per_contig.items()]
    dup_read = [v for v, _ in dup if v is not None]
    tandem_read = [v for v, _ in tandem if v is not None]

    cal_genes = [r for rs in genes.values() for r in rs
                 if r["placed_band_calibrated"] == "True"]
    mobile = [r for r in cal_genes if MOBILE.search(r["family_description"] or "")]

    out = {
        "what_this_is": (
            "two mutually exclusive partitions over the committed production assembly of "
            "prod_SRR34217566, derived from committed files only; neither is a novelty "
            "score and neither is an accuracy"
        ),
        "seed": args.seed,
        "seed_is_a_label": (
            "every input is committed and every rule here is a set operation, so this "
            "script is deterministic; the upstream directories commit seed 1 only"
        ),
        "library": "SRR34217566, Szeged municipal wastewater, 11,589,124 pairs",
        "total_contigs": TOTAL_CONTIGS,
        "total_bases": TOTAL_BASES,
        "sources": {
            "tier_1_routes": "results/prod_SRR34217566/run_s1/removal_evidence.tsv",
            "the_pile_the_run_committed": "results/prod_SRR34217566/run_s1/contigs.jsonl",
            "the_pile_after_the_skipped_index_is_opened":
                "results/redefine_pile/pile_after_s1.txt",
            "the_slice_that_index_names": "results/redefine_pile/newly_identified_s1.tsv",
            "the_shipped_viral_calls":
                "results/tool_adjudication/hapax_shipped_calls.txt",
            "family_placement_per_gene": "results/family_floor/family_calls_s1.tsv",
            "structural_placement_per_gene":
                "results/structure_sort/structure_calls_s1.tsv",
            "per_contig_shape_fields": "results/unknown_census/per_contig_s1.tsv",
        },
        "priority_order": [name for name, _ in fates],
        "fates": {name: len(members) for name, members in fates},
        "fate_shares": {name: round(len(members) / TOTAL_CONTIGS, 6)
                        for name, members in fates},
        "fate_bases": {name: sum(length[c] for c in members)
                       for name, members in fates},
        "fate_base_shares": {name: round(sum(length[c] for c in members) / TOTAL_BASES, 6)
                             for name, members in fates},
        "identification_re_derived": {
            "contigs_named": sum(len(m) for n, m in fates if not n.startswith("residue")),
            "contig_share": round(sum(len(m) for n, m in fates
                                      if not n.startswith("residue")) / TOTAL_CONTIGS, 4),
            "base_share": round(sum(length[c] for n, m in fates
                                    if not n.startswith("residue") for c in m)
                                / TOTAL_BASES, 4),
            "what_the_run_itself_recorded": {
                "indexes_the_stage_actually_read":
                    split["operating_point"]["protein_dbs"],
                "identified_frac": round(split["identified_frac"], 4),
                "identified_bases_frac": round(split["identified_bases_frac"], 4),
                "why_it_is_lower": (
                    "the run identified contigs against the viral index alone because "
                    "prepare.py passed one of the two declared protein indexes "
                    "(results/PROVENANCE.md debt 7); the re-derived figure opens the "
                    "second one at the same operating point and nothing else changes"
                ),
            },
        },
        "identified_contigs": len(identified),
        "route_overlaps": {
            "+".join(r): n for r, n in sorted(
                collections.Counter(tuple(sorted(v)) for v in routes.values()).items())
        },
        "routes_per_contig": dict(collections.Counter(len(v) for v in routes.values())),
        "viral_hit_contigs": len(viral_hit),
        "shipped_calls": len(shipped),
        "two_censuses_that_do_not_line_up": {
            "contigs_with_a_viral_protein_hit_in_the_evidence_table": len(viral_hit),
            "contigs_the_false_call_gates_scored": gate_census,
            "difference": len(viral_hit) - gate_census,
            "consequence": (
                "the refused count below is a difference between two censuses that "
                f"differ by {len(viral_hit) - gate_census}: the evidence table holds "
                f"{len(viral_hit)} contigs with a viral protein hit at bitscore 50 and "
                f"the gates scored {gate_census}. WHICH contigs those are cannot be "
                "recovered from committed output, because the gates commit the count "
                "and not the membership, so the nine sit inside 'refused' and are "
                "neither named nor subtracted"
            ),
        },
        "residue": {
            "contigs": len(pile),
            "causes": {name: len(members) for name, members in residue_causes},
            "cause_shares": {name: round(len(members) / len(pile), 6)
                             for name, members in residue_causes},
            "length_bands_by_cause": {name: length_bands(members)
                                      for name, members in residue_causes},
            "genes_asked": sum(len(v) for v in genes.values()),
            "contigs_with_a_gene_asked": len(genes),
            "median_length_nt": statistics.median(length[c] for c in pile),
            "shortest_nt": min(length[c] for c in pile),
            "too_short_for_a_60_aa_gene_by_arithmetic": sum(
                1 for c in no_gene if length[c] < MIN_NT_FOR_A_GENE),
            "min_nt_for_a_60_aa_gene": MIN_NT_FOR_A_GENE,
            "assembler_shortest_contig_nt": min(length.values()),
        },
        "what_was_never_asked": {
            "structural_profile": {
                "contigs_asked": len(struct_asked),
                "contigs_placed": len(structural),
                "contigs_in_the_residue_never_asked": len(pile - struct_asked),
                "why": (
                    "results/structure_sort/ ran on the 322 genes of the long-contig "
                    "residue of the family sort, not on the 9,071 genes the floor-free "
                    "run asks, so its placements are a floor on what a structural "
                    "profile would reach and the count beside it is not a negative"
                ),
            },
            "uncalibrated_gene_band": {
                "genes_in_the_401_plus_band": sum(
                    1 for rs in genes.values() for r in rs if r["aa_band"] == "401+"),
                "contigs_whose_only_raw_call_is_in_it": len(uncalibrated),
                "why": (
                    "a dinucleotide shuffle cannot leave a long ORF, so that band drew 1 "
                    "null gene in 8,299 over three replicates and has no bar; SPEC §12.8 "
                    "carries the experiment that would fill it"
                ),
            },
        },
        "low_complexity_is_not_the_cause": {
            "channel_1": {
                "field": "kmer16_duplicate_frac",
                "bar": DUP16_BAR,
                "contigs_with_a_reading": len(dup_read),
                "median": round(statistics.median(dup_read), 4),
                "max": round(max(dup_read), 4),
                "over_the_bar": sum(1 for v in dup_read if v >= DUP16_BAR),
            },
            "channel_2": {
                "field": "tandem_identity",
                "bar": TANDEM_IDENTITY_BAR,
                "contigs_with_a_reading": len(tandem_read),
                "median": round(statistics.median(tandem_read), 4),
                "max": round(max(tandem_read), 4),
                "over_the_bar": sum(1 for v in tandem_read if v >= TANDEM_IDENTITY_BAR),
            },
            "contigs_with_no_reading": len(per_contig) - len(dup_read),
            "join_flagged": sum(1 for r in per_contig.values()
                                if r["join_flag"] == "True"),
            "reading": (
                "both channels are read over the 8,130 residue contigs with no calibrated "
                "family call, which is the population the question is about; the tandem "
                "channel's maximum over all of them sits below its bar, so a repeat shape "
                "accounts for no part of this residue, and the duplicate-k-mer channel "
                "accounts for at most its own count."
            ),
        },
        "what_the_placed_residue_is": {
            "calibrated_genes": len(cal_genes),
            "distinct_families": len({r["family"] for r in cal_genes if r["family"]}),
            "top_families": collections.Counter(
                f"{r['family']} | {r['family_description']}"
                for r in cal_genes if r["family"]).most_common(12),
            "roles_the_vocabulary_fired": dict(collections.Counter(
                r["role"] for r in cal_genes if r["role"] and r["role"] != "other")),
            "mobile_element_shaped": {
                "genes": len(mobile),
                "contigs": len({r["contig"] for r in mobile}),
                "families": collections.Counter(
                    r["family"] for r in mobile).most_common(10),
                "bound": (
                    "read off a Pfam family description with a non-exhaustive word list, "
                    "so a floor; it can only be asked of the "
                    f"{len(placed):,} residue contigs that carry a placed family at all, "
                    "and is undeterminable for the rest, because there is no description "
                    "to read"
                ),
            },
        },
        "bounds": [
            "the fate is the highest route in a declared priority order, not a property "
            "of the contig: 2,992 identified contigs carry two routes and 13 carry three",
            "every count is a count at the operating point its own stage declares, and "
            "none of them is an accuracy: there is no independent label for any contig "
            "here",
            "'nothing reached it' is the absence of an identification, never a claim of "
            "novelty (SPEC §11.1)",
            "the structural stage asked 322 genes of a long-contig residue, so its 58 "
            "contigs are a floor and the residue it did not reach is not a negative",
            "this is one library on one date; the identifiable fraction of the same plant "
            "eight months apart moves 22.7% to 40.7% (results/dna_rna_pair/)",
        ],
        "script": "experiments/contig_fates.py",
        **provenance.provenance(__file__),
    }

    args.out.parent.mkdir(parents=True, exist_ok=True)
    args.out.write_text(json.dumps(out, indent=2) + "\n")

    cause_of = {c: name for name, members in residue_causes for c in members}
    fate_of = {c: name for name, members in fates for c in members}
    with args.table.open("w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(["contig", "length_nt", "fate", "residue_cause",
                    "tier1_routes", "tier1_indexes"])
        for contig in sorted(fate_of, key=lambda c: (-length[c], c)):
            w.writerow([contig, length[contig], fate_of[contig],
                        cause_of.get(contig, ""),
                        ";".join(sorted(routes.get(contig, ()))),
                        ";".join(sorted(indexes.get(contig, ())))])

    print(f"wrote {args.out} and {args.table}")
    for name, members in fates:
        print(f"  {len(members):>6}  {name}")


def _gate_census(root: Path) -> int:
    """How many contigs the false-call gates actually scored.

    Kept separate from the evidence table on purpose: the gates ran over the region
    contest's own census, and a contig with a viral hit the gates never scored is a
    refusal rather than a rejection. `results/tool_adjudication/` re-derived both from
    clean and found the two differ by nine. A COUNT is all that is recoverable -- the
    gates commit `called_before_the_contest` and not the membership behind it - so this
    returns an int and the difference is reported rather than attributed.
    """
    path = root / "results/false_call_cut/false_call_cut_library_sprot_nonviral_s1.json"
    if not path.exists():
        raise SystemExit(f"{path} is not in this tree")
    doc = json.loads(path.read_text())
    return int(doc["arms"]["all"]["called_before_the_contest"])


if __name__ == "__main__":
    main()
