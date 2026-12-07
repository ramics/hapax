#!/usr/bin/env python3
""""All the RNA" as its own output: price a looser operating point inside the RNA scope.

READ `experiments/rna_all.json` FIRST; it is the pre-declaration and its sha256 is in this
script's manifest. `results/rna_only_scope/` measured what restricting to RNA costs - the
plasmid false-call rate goes to 0.00% at no loss of RNA recall, against two thirds of the
output given up. It did not ask the question that makes the scope worth anything: if the
tool only answers about RNA viruses, can it afford a looser operating point and find RNA it
currently misses? This answers that, and prices it against the negative that report declared
unreachable.

THE NEGATIVE, AND WHY IT IS REACHABLE AFTER ALL. An RNA-only output's false calls are host
transcripts, ribosomal RNA and cellular mRNA, not plasmids. `results/contig_fates/` already
partitions the production library's 45,180 contigs and 14,934 of them are named cellular,
ribosomal or taxonomic background - by Kraken2 and SILVA, instruments the protein route
never consults - and `results/prod_SRR34217566/sample_contigs.fa.gz` carries the sequences.
So an RNA-scoped protein call landing on that partition is a false call by a SECOND
instrument, on the real library. Its bias runs both ways and neither direction can be
removed here: a genuine RNA virus whose contig Kraken2 named would be counted as a false
call, and Kraken2 naming a contig cellular does not prove it carries no virus. Both are
stated wherever the number appears, and it is never reported as a false-positive rate full
stop.

WHY THE NULL IS EVALUATED AT EVERY GRID POINT. What has kept the shuffled arm empty in every
run of this project is the operating bitscore, and nobody has measured where it stops doing
so: DIAMOND at `--evalue 10` against 683,081 proteins reports a great deal below 50 bits.
A null measured at the strict setting and quoted beside a loose setting's recall is the same
error class as a control that cannot fail, and this is a run whose whole point is to move
that setting.

WITNESS-OFF IS AN EXPLICIT GRID AXIS, NOT AN EMPTY TABLE. Passing an empty subject-side table
turns the witness off, and that is exactly the defect the witness's own wiring shipped with -
a run where it never applied reported the pre-witness rate under the post-witness label. So
the axis is named in the manifest at every point, and `main` still refuses an empty table
that was meant to be a real one.
"""
from __future__ import annotations

import argparse
import collections
import gzip
import json
import random
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))

import plasmid_below_one as pbo          # noqa: E402  the cascade, the ROC code
import plasmid_calls as pc               # noqa: E402
import provenance                        # noqa: E402
import region_contest as rc              # noqa: E402
import search_hits                       # noqa: E402
import rna_only_scope as ros             # noqa: E402  the label table and the scope rule

DECL = Path(__file__).resolve().parent / "rna_all.json"

#: The declared grid. The shipped point - 50 / 0 / witness on - is in it and is asserted.
BITSCORES = (50.0, 40.0, 35.0, 30.0, 25.0)
MARGINS = (0.0, -25.0, -50.0)
WITNESS = ("on", "off")

#: AMENDMENT 2, added after the declared grid ran and before its numbers reached any prose.
#: THE DECLARED BITSCORE AXIS IS NOT THE BINDING FLOOR. `region_contest.read_hsps` drops
#: every HSP with an E-value above 1e-5 BEFORE any bitscore applies, so on the production
#: library the declared sweep saturates: the protein tier reads 5,442 at 50 bits and 5,758
#: at 40, 35, 30 and 25 alike, and the shuffled arm stays at exactly 0 at every one of
#: them although its hit table holds 1.48 MB of rows. The real lever was never in the grid.
#: Prediction P1 said the bitscore floor was the lever that mattered; it is not, and the
#: thing that matters is an operating point this project has never reported beside a number.
#: The declaration is not edited - manifests pin it by sha256 - so the E-value axis is here,
#: labelled POST_HOC wherever it appears, and the declared grid's saturation is reported as
#: the measurement that found it.
EVALUES_POST_HOC = (1e-5, 1e-3, 1e-1, 1.0)
MARGINS_SWEPT = (0.0, -50.0)


class Disagrees(pbo.Disagrees):
    """Raised instead of continuing from a reproduction that did not reproduce."""


def read_fasta(path: Path) -> dict[str, str]:
    opener = gzip.open if path.suffix == ".gz" else open
    out: dict[str, str] = {}
    name, buf = None, []
    with opener(path, "rt") as fh:
        for line in fh:
            if line.startswith(">"):
                if name:
                    out[name] = "".join(buf)
                name, buf = line[1:].split()[0], []
            else:
                buf.append(line.strip())
    if name:
        out[name] = "".join(buf)
    return out


def cut_band(seqs: dict[str, str], width: int, rng: random.Random) -> dict[str, str]:
    """One window of `width` per record, at a seeded offset. Records shorter than it are skipped.

    Cut here and not by `public_bench_sets.py`, whose `--bands` consumes that script's shared
    RNG and gives 997 plasmid fragments where the published number is 995. The skipped-short
    count is returned with the arm, because a band that silently drops a third of its records
    reads as a recall on 365 when it is a recall on 240.
    """
    out: dict[str, str] = {}
    skipped = 0
    for name in sorted(seqs):
        s = seqs[name]
        if len(s) < width:
            skipped += 1
            continue
        off = rng.randrange(0, len(s) - width + 1)
        out[f"{name}|b{width}|{off}"] = s[off:off + width]
    return {"seqs": out, "census": {"offered": len(seqs), "cut": len(out),
                                    "skipped_shorter_than_the_band": skipped,
                                    "width": width}}


def write_fasta(seqs: dict[str, str], path: Path) -> None:
    with path.open("w") as fh:
        for k, v in seqs.items():
            fh.write(f">{k}\n")
            for i in range(0, len(v), 70):
                fh.write(v[i:i + 70] + "\n")


def read_fates(path: Path) -> dict[str, str]:
    """contig -> fate, from `results/contig_fates/contig_fates_s1.tsv`, a committed INPUT."""
    out: dict[str, str] = {}
    with open(path) as fh:
        head = fh.readline().rstrip("\n").split("\t")
        ci = {k: i for i, k in enumerate(head)}
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if len(f) > ci["fate"]:
                out[f[ci["contig"]]] = f[ci["fate"]]
    if not out:
        raise Disagrees(f"{path} gave no fates; the whole negative rests on this partition")
    return out


CELLULAR_FATE = "named cellular, ribosomal or taxonomic background"


def grid_point(names: list[str], viral: dict, cellular: dict, subject_cellular: dict,
               lab: dict[str, str], *, bits: float, margin: float, witness: str,
               overlap: float, significance: float = 1e-5) -> dict:
    """One point of the declared grid, with and without the scope gate.

    `witness == "off"` passes an EMPTY subject-side table, which is how the witness is
    turned off; it is named in the result so that it can never be confused with the
    accidental-empty-table defect the witness's wiring once shipped.
    """
    table = subject_cellular if witness == "on" else {}
    w = pbo.winning_rows(names, viral, cellular, table, overlap=overlap, margin=margin,
                         operating_bitscore=bits)
    called = set(w["rows"])
    # Every subject this point can see must be IN the label table. An absent subject reads
    # as not-RNA and would make a looser point refuse the calls it exists to admit, which
    # is a programming error rather than a measurement - distinct from a subject that is in
    # the table and resolved to `unresolved`, which is a declared class.
    missing = {r["subject"] for surv in w["base"].values() for r in surv} - set(lab)
    if missing:
        raise Disagrees(
            f"{len(missing)} subjects reachable at bits={bits} significance={significance} "
            f"are absent from the label table, e.g. {sorted(missing)[:3]}. An absent "
            f"subject is read as not-RNA, so this point would under-report in scope by an "
            f"amount that depends on which other arms share the invocation.")
    in_scope = {n for n, r in w["rows"].items()
                if ros.scope_keeps(n, w["base"].get(n, []), r, lab,
                                   variant="orthornavirae", strict=False)}
    return {"bits": bits, "margin": margin, "witness": witness,
            "significance": significance,
            "protein_tier": sum(1 for n in names if viral.get(n)
                                and max(v["bits"] for v in viral[n]) >= bits),
            "contest_survivors": len(w["base"]),
            "called": len(called), "in_scope": len(in_scope),
            "_called": called, "_in_scope": in_scope, "_rows": w["rows"],
            "_base": w["base"]}


def band_main(argv: list[str]) -> None:
    """`rna_all.py band`: cut one declared band and write it with its census.

    A separate entry point because the band is an ARM and not a measurement: it is cut
    once, committed as a census, and then searched like any other arm. Keeping it out of
    the measurement's own invocation is what stops a re-run of the grid from silently
    re-cutting the queries under it.
    """
    ap = argparse.ArgumentParser(prog="rna_all.py band")
    ap.add_argument("--fasta", type=Path, required=True)
    ap.add_argument("--width", type=int, required=True)
    ap.add_argument("--out", type=Path, required=True)
    ap.add_argument("--census", type=Path, required=True)
    ap.add_argument("--seed", type=int, default=1)
    a = ap.parse_args(argv)
    cut = cut_band(read_fasta(a.fasta), a.width, random.Random(a.seed))
    write_fasta(cut["seqs"], a.out)
    cut["census"]["seed"] = a.seed
    cut["census"]["source"] = str(a.fasta)
    cut["census"]["source_sha256"] = provenance._sha(a.fasta)
    json.dump(cut["census"], a.census.open("w"), indent=1, sort_keys=True)
    print(json.dumps(cut["census"]))


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--arm", action="append", default=[], required=True,
                    metavar="NAME=VIRAL,CELLULAR",
                    help="an arm and its two hit tables")
    ap.add_argument("--arm-names", action="append", default=[], metavar="NAME=FASTA_OR_SETS",
                    help="where an arm's query names come from, when not every query has a hit")
    ap.add_argument("--subject-cellular", action="append", default=[],
                    metavar="NAME=PATH",
                    help="the witness's blastp per arm group; `default` is the fallback key")
    ap.add_argument("--viral-faa", type=Path, required=True)
    ap.add_argument("--catalog", type=Path, action="append", required=True)
    ap.add_argument("--nodes-dmp", type=Path, required=True)
    ap.add_argument("--tier-of", action="append", default=[], metavar="ARM=TIER",
                    help="apply a results/distant_range/ tier removal to an arm's viral "
                         "hits. The tier is a hit FILTER over one search, composed so each "
                         "is a superset of the one above; imported from distant_range, "
                         "never re-typed.")
    ap.add_argument("--panel-cds-hits", type=Path, default=None,
                    help="the panel CDS blastp: half the tier removal. Without it a tier is "
                         "shallower than the published one and reads as retention.")
    ap.add_argument("--fates", type=Path, default=None,
                    help="results/contig_fates/contig_fates_s1.tsv, an INPUT: the negative")
    ap.add_argument("--expect", action="append", default=[],
                    metavar="ARM:TIER/CONTEST/CALLED/IN_SCOPE",
                    help="the shipped point's published column for an arm, asserted first")
    ap.add_argument("--out", type=Path, required=True)
    ap.add_argument("--seed", type=int, default=1)
    args = ap.parse_args()

    args.out.mkdir(parents=True, exist_ok=True)
    rng = random.Random(args.seed)
    overlap, _shipped_margin = rc.production_point()
    decl = json.loads(DECL.read_text())

    subj_tables: dict[str, dict] = {}
    for spec in args.subject_cellular:
        k, p = spec.split("=", 1)
        t = rc.read_hsps(Path(p), program="diamond_blastp")
        if not t:
            raise Disagrees(f"{p} gave no subject-side rows. An empty witness table keeps "
                            f"every call and reads as 'the witness removed nothing', which "
                            f"is the defect its own wiring shipped with - and this run has "
                            f"an explicit witness=off axis, so an accidental empty table "
                            f"would be indistinguishable from a declared grid point.")
        subj_tables[k] = t
    if "default" not in subj_tables:
        raise SystemExit("--subject-cellular default=PATH is required")

    names_src = {}
    for spec in args.arm_names:
        k, p = spec.split("=", 1)
        names_src[k] = Path(p)

    man = {
        "seed": args.seed,
        "declaration": {"path": DECL.name, "sha256": provenance._sha(DECL)},
        "production_point": {"overlap": overlap, "margin_bits": _shipped_margin},
        "grid": {"operating_bitscore": list(BITSCORES), "contest_margin_bits": list(MARGINS),
                 "subject_witness": list(WITNESS),
                 "the_shipped_point": {"bits": pbo.OPERATING_BITSCORE, "margin": 0.0,
                                       "witness": "on"}},
        "inputs_that_are_committed_results": {
            "release_catalogues": [{"path": str(c), "sha256": provenance._sha(c)}
                                   for c in args.catalog],
        },
        "amendment_2_the_declared_bitscore_axis_is_not_the_binding_floor": {
            "what_was_declared": "a sweep of the operating bitscore from 50 down to 25",
            "what_it_does": "nothing below about 40 bits, because region_contest.read_hsps "
                            "drops every HSP above E = 1e-5 before any bitscore applies",
            "the_tell": "the protein tier saturates and the shuffled arm reads exactly 0 at "
                        "every declared bitscore although its hit table holds rows",
            "added_post_hoc": {"significance": list(EVALUES_POST_HOC),
                               "margins_at_the_added_points": list(MARGINS_SWEPT)},
            "why_the_declaration_is_not_edited":
                "every manifest pins experiments/rna_all.json by sha256; editing a "
                "pre-registration breaks the link to the runs that cite it. The declared "
                "axis's saturation is reported as the measurement that found this.",
            "the_wider_consequence": "every 'operating bitscore 50' this project has "
                "reported is conditional on an E-value of 1e-5 that no table carries. "
                "region_contest.read_hsps now takes the value as a keyword so it can be "
                "swept without a second parser; its default is unchanged.",
        },
        "amendment_3_the_label_table_had_its_own_operating_point": {
            "what_went_wrong": "the label table was built from the hit tables AS READ at "
                               "the shipped significance, so a subject reachable only at a "
                               "looser E-value was absent from it, labelled 'unresolved', "
                               "and read as not-RNA - which refuses exactly the calls the "
                               "looser points exist to admit",
            "the_tell": "with four arms the production library read 343 in scope at "
                        "E = 1e-3 and with eight arms 351, from the same hit tables. The "
                        "answer depended on which other arms were in the invocation.",
            "how_it_was_found": "running the grid twice with different arm sets, which was "
                                "not a test aimed at this",
            "the_fix": "the table is built from every subject in every hit file at ANY "
                       "E-value, and grid_point RAISES on a subject reachable at the point "
                       "being read but absent from the table. Two tests separate 'absent' "
                       "(an error) from 'present but outside every known lineage' (the "
                       "declared unresolved class).",
        },
        "arms": {}, "points": {},
    }

    expect = {}
    for spec in args.expect:
        a, nums = spec.split(":", 1)
        expect[a] = tuple(int(x) for x in nums.split("/"))

    fates = read_fates(args.fates) if args.fates else {}
    if fates:
        man["inputs_that_are_committed_results"]["contig_fates"] = {
            "path": str(args.fates), "sha256": provenance._sha(args.fates),
            "by_fate": dict(collections.Counter(fates.values())),
            "the_negative_partition": CELLULAR_FATE,
            "its_bias_runs_both_ways": decl["negatives"][
                "the_direction_of_that_negative's_bias_and_the_control_that_does_not_exist_for_it"],
        }

    arms: dict[str, dict] = {}
    for spec in args.arm:
        name, paths = spec.split("=", 1)
        vp, cp = (Path(x) for x in paths.split(","))
        viral = rc.read_hsps(vp)
        cellular = rc.read_hsps(cp)
        src = names_src.get(name)
        if src is None:
            names = sorted(set(viral) | set(cellular))
        elif src.is_dir():
            names = pbo.read_arm(src, name)
        else:
            names = sorted(read_fasta(src))
        arms[name] = {"names": names, "viral": viral, "cellular": cellular,
                      "viral_path": str(vp), "cellular_path": str(cp)}
        man["arms"][name] = {"asked": len(names),
                             "queries_with_any_viral_row": len(viral),
                             "viral_hits": str(vp), "cellular_hits": str(cp)}

    # ---- tier arms: one arm per (source arm, tier), the removal applied to the SUBJECTS
    tier_of = {}
    for spec in args.tier_of:
        a2, t = spec.split("=", 1)
        tier_of.setdefault(a2, []).append(t)
    if tier_of:
        import distant_range as dr
        if not args.panel_cds_hits:
            raise SystemExit("--tier-of needs --panel-cds-hits; without the CDS route the "
                             "tier removal is half of what the published one is, which "
                             "reads as retention rather than as a shallower tier")
        for src, tiers in tier_of.items():
            base = arms[src]
            filt = dr.tier_filters(args.panel_cds_hits,
                                   genome_hits=Path(base["viral_path"]))
            for t in tiers:
                removed = filt[t]
                name = f"{src}@{t}"
                vt = args.out / f"viral_{name}.tsv"
                # The filtered table is written out so the E-value sweep can re-read it
                # through region_contest's own parser rather than a second one.
                with open(base["viral_path"]) as fh, vt.open("w") as o:
                    for line in fh:
                        f2 = line.split("\t")
                        if len(f2) > 1 and f2[1] not in removed:
                            o.write(line)
                arms[name] = {"names": base["names"],
                              "viral": rc.read_hsps(vt),
                              "cellular": base["cellular"],
                              "viral_path": str(vt),
                              "cellular_path": base["cellular_path"]}
                man["arms"][name] = {"asked": len(base["names"]),
                                     "queries_with_any_viral_row": len(arms[name]["viral"]),
                                     "tier": t, "index_proteins_removed": len(removed),
                                     "viral_hits": str(vt),
                                     "cellular_hits": base["cellular_path"]}

    # THE LABEL TABLE IS BUILT FROM EVERY SUBJECT IN EVERY HIT FILE AT ANY E-VALUE, not
    # from the tables read at the shipped significance. A subject that only appears at a
    # looser E-value would otherwise be absent from the table, and `scope_keeps` reads an
    # absent subject as not-RNA - so the looser grid points would silently REFUSE exactly
    # the calls they exist to admit, and the size of that refusal would depend on which
    # other arms happened to be in the same invocation. That is what it did: with four arms
    # the production library read 343 in scope at E=1e-3 and with eight arms 351, from the
    # same hit tables. Found by running the grid twice with different arm sets.
    all_subjects: set[str] = set()
    for a in arms.values():
        for path in (a["viral_path"],):
            for row in search_hits.read_hits(Path(path), program="diamond_blastx"):
                all_subjects.add(row["sseqid"])
    catalog: dict[str, int] = {}
    for c in args.catalog:
        for k, v in ros.read_catalog(c).items():
            catalog.setdefault(k, v)
    lab, census = ros.label_subjects(all_subjects, catalog, args.nodes_dmp and
                                     ros.read_taxonomy(args.nodes_dmp))
    man["C4_label_table"] = census

    # ---- the grid --------------------------------------------------------------------
    for name, a in arms.items():
        table = subj_tables.get(name) or subj_tables.get(name.split("@")[0]) \
            or subj_tables["default"]
        pts = {}
        for sig in EVALUES_POST_HOC:
            # Re-read the tables at this significance. The parser is region_contest's own,
            # with its new keyword, not a copy: a second parser here is the defect class
            # this repo has paid for most often.
            viral_s = (a["viral"] if sig == 1e-5
                       else rc.read_hsps(Path(a["viral_path"]), significance=sig))
            cell_s = (a["cellular"] if sig == 1e-5
                      else rc.read_hsps(Path(a["cellular_path"]), significance=sig))
            for bits in BITSCORES:
                for margin in (MARGINS if sig == 1e-5 else MARGINS_SWEPT):
                    for witness in WITNESS:
                        key = (f"b{bits:.0f}_m{margin:.0f}_w{witness}"
                               if sig == 1e-5
                               else f"e{sig:g}_b{bits:.0f}_m{margin:.0f}_w{witness}")
                        pts[key] = grid_point(
                            a["names"], viral_s, cell_s, table, lab, bits=bits,
                            margin=margin, witness=witness, overlap=overlap,
                            significance=sig)
        a["points"] = pts
        shipped = pts[f"b{pbo.OPERATING_BITSCORE:.0f}_m0_won"]
        col = (shipped["protein_tier"], shipped["contest_survivors"],
               shipped["called"], shipped["in_scope"])
        if name in expect and col != expect[name]:
            raise Disagrees(
                f"{name}: the shipped grid point reads tier/contest/called/in_scope = "
                f"{col}, the declaration's published column is {expect[name]}. Nothing "
                f"looser is read from a cascade that does not reproduce at its own point.")
        man["points"][name] = {
            k: {kk: vv for kk, vv in v.items() if not kk.startswith("_")}
            for k, v in pts.items()}
        man["points"][name]["_shipped_key"] = f"b{pbo.OPERATING_BITSCORE:.0f}_m0_won"

    # ---- what the loosening BUYS, per arm, against the shipped point ------------------
    for name, a in arms.items():
        shipped = a["points"][f"b{pbo.OPERATING_BITSCORE:.0f}_m0_won"]["_in_scope"]
        gained = {}
        for key, p in a["points"].items():
            extra = p["_in_scope"] - shipped
            lost = shipped - p["_in_scope"]
            row = {"extra": len(extra), "lost": len(lost)}
            if fates and name in ("prod_contigs", "prod_shuffled"):
                row["extra_by_fate"] = dict(collections.Counter(
                    fates.get(n, "not in the partition") for n in extra))
                row["in_scope_by_fate"] = dict(collections.Counter(
                    fates.get(n, "not in the partition") for n in p["_in_scope"]))
                cell = {n for n in p["_in_scope"] if fates.get(n) == CELLULAR_FATE}
                ncell = sum(1 for f in fates.values() if f == CELLULAR_FATE)
                row["on_the_named_cellular_partition"] = {
                    "called": len(cell), "of": ncell,
                    "rate": round(len(cell) / ncell, 6) if ncell else None}
            gained[key] = row
        man["points"][name]["_gain_over_the_shipped_point"] = gained

    # ---- C5: are the extra calls nameable or diffuse? --------------------------------
    man["C5_subjects_behind_the_extra_calls"] = {}
    defl = pc.deflines(args.viral_faa, all_subjects)

    def census(extra: set, rows: dict) -> dict:
        """C5: a rate cannot tell a concentrated set of extra calls from a diffuse one.

        The product is taken from the winning subject's defline, organism bracket stripped,
        so `3x rna-dependent rna polymerase` and `3x (no product)` are different findings.
        """
        prods: collections.Counter = collections.Counter()
        for n in extra:
            d = defl.get(rows[n]["subject"], "")
            d = d.split(" ", 1)[1] if " " in d else d
            prods[d.rsplit("[", 1)[0].strip().lower()] += 1
        return {"extra": len(extra), "distinct_products": len(prods),
                "commonest": prods.most_common(10),
                "share_in_the_top_three": round(
                    sum(n for _p, n in prods.most_common(3)) / len(extra), 6)
                if extra else None}

    for name, a in arms.items():
        shipped = a["points"][f"b{pbo.OPERATING_BITSCORE:.0f}_m0_won"]["_in_scope"]
        block, cellblock = {}, {}
        for key, p in a["points"].items():
            extra = p["_in_scope"] - shipped
            if not extra:
                continue
            block[key] = census(extra, p["_rows"])
            # The declaration asks for this census on the NAMED-CELLULAR partition
            # specifically, because that is the arm whose false calls the loosening is
            # being priced against, and a product list for the whole library does not
            # answer it: the cellular extras are a handful inside a hundred.
            if fates and name == "prod_contigs":
                cell = {n for n in extra if fates.get(n) == CELLULAR_FATE}
                if cell:
                    cellblock[key] = census(cell, p["_rows"])
        man["C5_subjects_behind_the_extra_calls"][name] = block
        if cellblock:
            man["C5_subjects_behind_the_extra_calls"][
                f"{name}_on_the_named_cellular_partition"] = cellblock

    man["provenance"] = provenance.provenance(__file__)
    out = args.out / f"rna_all_s{args.seed}.json"
    json.dump(man, out.open("w"), indent=1, sort_keys=True, default=str)
    print(f"wrote {out}")


if __name__ == "__main__":
    if len(sys.argv) > 1 and sys.argv[1] == "band":
        band_main(sys.argv[2:])
    else:
        main()
