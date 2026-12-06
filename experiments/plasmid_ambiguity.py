#!/usr/bin/env python3
"""Tier the plasmid negative set by what external evidence says it is, then re-read
hapax's false-call rate and every arm of results/plasmid_calls/ on the clean tier.

WHY THIS EXISTS. results/plasmid_calls/ measures hapax at 13.77% on 995 real plasmid
fragments against geNomad's 0.6%, prices every fix it could find, and ends by naming what
it does not have: *"a negative set whose phage-plasmid and prophage regions are annotated,
so that a removed call can be adjudicated rather than counted"*. SPEC 12.16 carries it.
`experiments/public_benchmarks.json` has said the same thing about this arm since the day
it was declared - "a false-call rate on this arm is an upper bound on error". Nobody had
measured how loose that bound is. That is the whole question here, and the answer has to be
able to be *not very*.

WHAT IS AND IS NOT RE-COMPUTED. The tiers are a PARTITION of the same 995 fragments, so
every tier's rate is exact arithmetic over the per-fragment call sets
results/plasmid_calls/plasmid_calls_s1.json already publishes. The fragment DRAW is
re-staged because the identifiers of the 807 fragments that were asked and not called exist
nowhere on disk and are the denominator of every number here; and the check that it
reproduced is not a count but a set - every one of the 188 published survivors must be in
the regenerated draw, and this script RAISES if one is not. Where a freshly searched call
set is supplied with `--fresh`, the committed and the fresh sets are compared fragment by
fragment and the difference is reported rather than resolved silently.

THE TRAP THIS SCRIPT IS SHAPED AROUND. The fragment's own 1,500 nt is where hapax found its
viral protein. Any instrument that looks there is detecting viral protein homology by a
second route, so a tier built from on-fragment evidence would mean "nothing viral is
detectable here", which is close to the complement of "hapax called it" - and hapax's rate
would fall for a reason that has nothing to do with labels. That is the shape of the
serve-the-baseline trap. So the PRIMARY tiering uses only evidence lying outside the scored
fragment, which for these records is a median 98% of the replicon and which hapax never
saw; the on-fragment tiering is computed beside it and labelled as sharing a mechanism with
the call. Both are reported. Neither is allowed to be the only number.
"""
from __future__ import annotations

import argparse
import collections
import csv
import hashlib
import json
import sys
import time
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))

import provenance

FRAG_LEN_DEFAULT = 1500


def sha256(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def versionless(acc: str) -> str:
    return acc.rsplit(".", 1)[0]


def read_fasta_lengths(path: Path) -> dict[str, int]:
    out, name, n = {}, None, 0
    with path.open() as fh:
        for line in fh:
            if line.startswith(">"):
                if name:
                    out[name] = n
                name, n = line[1:].split()[0], 0
            else:
                n += len(line.strip())
    if name:
        out[name] = n
    return out


def tsv(path: Path) -> list[dict]:
    if not path.exists():
        raise SystemExit(f"{path} is missing. A stage that did not run and a stage that "
                         f"found nothing look identical in an empty table, so this is a "
                         f"refusal rather than an empty channel.")
    with path.open() as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def overlaps(a0: int, a1: int, b0: int, b1: int) -> bool:
    return a0 <= b1 and b0 <= a1


# ---------------------------------------------------------------------- the evidence table


def gather(args, decl: dict) -> tuple[dict, dict]:
    """Per record: every evidence item, with its span where it has one.

    An item is `{"channel", "what", "start", "end"}` and `start is None` means the channel
    carries no coordinates - a database membership, not a gene. The census beside it counts
    records per channel, because "no hallmark anywhere in the set" and "the hallmark channel
    did not run" must not look the same.
    """
    words = decl["the_hallmark_words"]
    structural = [w.lower() for w in words["virion_structural"]]
    nonstructural = [w.lower() for w in words["phage_nonstructural"]]

    ev: dict[str, list[dict]] = collections.defaultdict(list)
    census: dict = {"channels": collections.Counter(), "inputs": {}}

    # --- the published phage-plasmid catalogue -------------------------------------
    pp = json.loads((args.evidence / "pp_catalogue.json").read_text())
    pp_by_acc = pp["by_accession"]
    census["inputs"]["pp_catalogue"] = {k: v for k, v in pp.items() if k != "by_accession"}

    # --- NCBI's own product names, with the curators' coordinates ------------------
    ann = json.loads((args.evidence / f"annotation_{args.label}.json").read_text())
    census["inputs"]["ncbi_annotation"] = {
        "records_with_annotation": len(ann),
        "cds": sum(len(v) for v in ann.values())}
    import re
    pat = {w: re.compile(r"(?<![a-z])" + re.escape(w) + r"(?![a-z])")
           for w in structural + nonstructural}
    for acc, cdss in ann.items():
        for cds in cdss:
            name = (cds.get("protein") or "").lower()
            hit_s = [w for w in structural if pat[w].search(name)]
            hit_n = [w for w in nonstructural if pat[w].search(name)]
            if hit_s:
                ev[acc].append({"channel": "ncbi_structural", "what": cds["protein"],
                                "words": hit_s,
                                "start": cds["start"], "end": cds["end"]})
            elif hit_n:
                ev[acc].append({"channel": "ncbi_phage_other", "what": cds["protein"],
                                "words": hit_n,
                                "start": cds["start"], "end": cds["end"]})

    # --- the Pfam hallmark scan over those same CDS --------------------------------
    hall = json.loads((args.evidence / f"hallmarks_{args.label}.json").read_text())
    sel = json.loads((args.evidence / "hallmark_selection.json").read_text())
    words_by_family = sel.get("matched_words_by_family", {})
    coords = {cds["query"]: (acc, cds["start"], cds["end"], cds.get("protein", ""))
              for acc, cdss in ann.items() for cds in cdss}
    n_hall = 0
    for query, rows in hall.get("hits", {}).items():
        if query not in coords:
            continue
        acc, start, end, product = coords[query]
        n_hall += 1
        ev[acc].append({"channel": "pfam_hallmark",
                        "what": f"{rows[0]['family']} ({rows[0]['accession']})"
                                f" on {product[:60]}",
                        "words": words_by_family.get(rows[0]["family"], []),
                        "start": start, "end": end})
    census["inputs"]["pfam_hallmark"] = {
        "queries": hall.get("queries"), "models": hall.get("models_searched"),
        "proteins_with_a_hallmark": hall.get("proteins_with_a_hallmark"),
        "cds_located": n_hall, "selection": sel["selected"],
        "models_in_the_release": sel["models_in_release"],
        "pfam_source_sha256": sel["source_sha256"]}

    # --- geNomad: its own hallmark markers, and the prophage boundaries ------------
    gdir = args.genomad_records
    pre = args.genomad_prefix
    genes = tsv(gdir / f"{pre}_annotate" / f"{pre}_genes.tsv")
    gh = gp = 0
    for row in genes:
        acc = row["gene"].rsplit("_", 1)[0]
        desc = row.get("annotation_description") or ""
        if row.get("virus_hallmark") == "1":
            gh += 1
            ev[acc].append({"channel": "genomad_virus_hallmark",
                            "what": f"{row.get('marker')} {desc[:60]}",
                            "start": int(row["start"]), "end": int(row["end"])})
        elif row.get("plasmid_hallmark") == "1":
            gp += 1
            ev[acc].append({"channel": "genomad_plasmid_hallmark",
                            "what": f"{row.get('marker')} {desc[:60]}",
                            "start": int(row["start"]), "end": int(row["end"])})
    prov = tsv(gdir / f"{pre}_find_proviruses" / f"{pre}_provirus.tsv")
    for row in prov:
        ev[row["source_seq"]].append({
            "channel": "genomad_provirus", "what": f"provirus {row['seq_name']}",
            "start": int(row["start"]), "end": int(row["end"])})
    vsum = tsv(gdir / f"{pre}_summary" / f"{pre}_virus_summary.tsv")
    for row in vsum:
        ev[row["seq_name"]].append({
            "channel": "genomad_virus_call", "what":
                f"virus_score {row.get('virus_score')}, {row.get('n_hallmarks')} hallmarks",
            "start": None, "end": None})
    census["inputs"]["genomad"] = {
        "genes": len(genes), "virus_hallmark_genes": gh, "plasmid_hallmark_genes": gp,
        "provirus_regions": len(prov), "records_called_virus": len(vsum),
        "marker_set": "minimal (42,098 profiles); the full 227,897-profile set does not "
                      "fit 15 GB, measured, and fewer markers means fewer hallmarks found "
                      "- the under-reporting direction, which keeps viral records in the "
                      "clean tier and RAISES hapax's rate there"}

    # --- the cheapest channel: is this sequence also filed as viral ----------------
    viral = set()
    with args.viral_catalog.open() as fh:
        for line in fh:
            acc = line.split("\t", 1)[0]
            if acc.startswith(("NC_", "AC_")):
                viral.add(versionless(acc))
    census["inputs"]["refseq_viral_catalogue"] = {"genomic_accessions": len(viral)}

    for acc in list(ev) + list(pp_by_acc):
        pass  # no-op: the loop below walks the records, not the evidence
    return {"evidence": {k: v for k, v in ev.items()}, "pp": pp_by_acc,
            "refseq_viral": viral}, census


# ------------------------------------------------------------------------- the declared rule


def tier_of(items: list[dict], pp_class: str | None, in_refseq_viral: bool,
            record_len: int) -> tuple[str, list[str]]:
    """The rule of experiments/plasmid_ambiguity.json, applied to one fragment's evidence.

    `items` is the evidence this tiering is allowed to see - off-fragment only for the
    primary tiering, everything for the overlay. The reasons are returned with the tier
    because a tier with no audit trail is a label this repo cannot check.
    """
    why: list[str] = []
    structural = [i for i in items if i["channel"] in
                  ("pfam_hallmark", "ncbi_structural", "genomad_virus_hallmark")]
    prov = [i for i in items if i["channel"] == "genomad_provirus"]
    other = [i for i in items if i["channel"] in ("ncbi_phage_other",)]
    vcall = [i for i in items if i["channel"] == "genomad_virus_call"]
    big_prov = [i for i in prov
                if record_len and (i["end"] - i["start"] + 1) >= 0.5 * record_len]

    if in_refseq_viral:
        why.append("the accession is in the RefSeq viral directory")
    if pp_class == "Phage":
        why.append("the published catalogue calls it a phage")
    if big_prov:
        why.append(f"geNomad predicts a provirus over >=50% of the record "
                   f"({big_prov[0]['what']})")
    if len(structural) >= 3:
        why.append(f"{len(structural)} virion-structural hallmarks: "
                   + "; ".join(i["what"][:40] for i in structural[:3]))
    if why:
        return "likely_viral", why

    if pp_class == "P-P":
        why.append("the published catalogue calls it a phage-plasmid")
    if structural:
        why.append(f"{len(structural)} virion-structural hallmark(s): "
                   + "; ".join(i["what"][:40] for i in structural))
    if prov:
        why.append(f"geNomad predicts a provirus under 50% of the record "
                   f"({prov[0]['what']})")
    if vcall:
        why.append(f"geNomad calls the record a virus ({vcall[0]['what']})")
    if other:
        why.append(f"{len(other)} phage non-structural gene(s): "
                   + "; ".join(i["what"][:40] for i in other[:3]))
    if why:
        return "ambiguous", why

    if pp_class == "Plasmid":
        return "clean_screened", ["no viral evidence on any channel, and the published "
                                  "catalogue screened it and called it a plasmid"]
    return "clean_unscreened", ["no viral evidence on any channel, and no published "
                               "catalogue screened it"]


CLEAN = ("clean_screened", "clean_unscreened")

#: The words the declaration names as also labelling bacterial autolysins and colicin
#: release proteins. The `no_lysis_words` variant drops every evidence item whose ONLY
#: matched word is one of these, so that a tier resting on a colicin lysis gene can be
#: told from one resting on a terminase. Declared before any tier was assigned.
LYSIS_WORDS = {"holin", "endolysin", "spanin", "lysis"}


def without_lysis_words(items: list[dict]) -> list[dict]:
    out = []
    for i in items:
        w = set(i.get("words") or [])
        if w and w <= LYSIS_WORDS:
            continue
        out.append(i)
    return out


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--declaration", type=Path,
                    default=Path(__file__).with_name("plasmid_ambiguity.json"))
    ap.add_argument("--fragments", type=Path, required=True,
                    help="the regenerated neg_plasmid_b1500.fna, 995 fragments")
    ap.add_argument("--records", type=Path, required=True,
                    help="neg_plasmid.fna, the 1,000 whole records they are drawn from")
    ap.add_argument("--calls", type=Path, required=True,
                    help="results/plasmid_calls/plasmid_calls_s1.json")
    ap.add_argument("--fresh-calls", type=Path, default=None,
                    help="a freshly searched plasmid_calls manifest, compared against the "
                         "committed one fragment by fragment")
    ap.add_argument("--evidence", type=Path, required=True)
    ap.add_argument("--label", default="plasmid_records")
    ap.add_argument("--genomad-records", type=Path, required=True)
    ap.add_argument("--genomad-prefix", default="neg_plasmid")
    ap.add_argument("--genomad-fragments", type=Path, default=None)
    ap.add_argument("--genomad-fragment-prefix", default="neg_plasmid_b1500")
    ap.add_argument("--viral-catalog", type=Path, required=True)
    ap.add_argument("--phage-hallmarks", type=Path, default=None,
                    help="hallmarks_*.json for the real-phage positive control")
    ap.add_argument("--shuffled-hallmarks", type=Path, default=None)
    ap.add_argument("--out", type=Path, required=True)
    ap.add_argument("--frag-len", type=int, default=FRAG_LEN_DEFAULT)
    ap.add_argument("--seed", type=int, default=1)
    args = ap.parse_args()

    t0 = time.time()
    decl = json.loads(args.declaration.read_text())
    args.out.mkdir(parents=True, exist_ok=True)
    calls = json.loads(args.calls.read_text())
    arm = calls["arms"]["neg_plasmid_b1500"]

    frags = read_fasta_lengths(args.fragments)
    rec_len = read_fasta_lengths(args.records)
    survivors = dict(arm["strata_of_the_contest_survivors"]["per_contig"])

    # --- C4: the reproduction check, as a set and not as a count -------------------
    missing = sorted(set(survivors) - set(frags))
    if missing:
        raise SystemExit(
            f"{len(missing)} of {len(survivors)} published contest survivors are not in "
            f"{args.fragments} (e.g. {missing[:3]}). The fragment draw did not reproduce, "
            f"so this is a different population wearing the published numbers.")
    if len(frags) != arm["asked"]:
        raise SystemExit(f"{len(frags)} fragments regenerated against {arm['asked']} asked")

    tables, census = gather(args, decl)
    ev, pp, refseq_viral = tables["evidence"], tables["pp"], tables["refseq_viral"]

    # --- tier every fragment, twice ------------------------------------------------
    rows = []
    for fid in sorted(frags):
        acc, _, start = fid.split("|")
        start = int(start)
        end = start + args.frag_len - 1
        vacc = versionless(acc)
        items = ev.get(acc, []) + ev.get(vacc, [])
        off = [i for i in items
               if i["start"] is None or not overlaps(i["start"], i["end"], start, end)]
        on = [i for i in items
              if i["start"] is not None and overlaps(i["start"], i["end"], start, end)]
        pp_class = (pp.get(vacc) or {}).get("class")
        in_viral = vacc in refseq_viral
        tier, why = tier_of(off, pp_class, in_viral, rec_len.get(acc, 0))
        tier_on, why_on = tier_of(items, pp_class, in_viral, rec_len.get(acc, 0))
        tier_nl, _ = tier_of(without_lysis_words(off), pp_class, in_viral,
                             rec_len.get(acc, 0))
        rows.append({
            "fragment": fid, "accession": acc, "record_len": rec_len.get(acc, 0),
            "frag_start": start, "pp_class": pp_class or "absent",
            "in_refseq_viral": in_viral, "tier": tier, "why": why,
            "tier_with_the_fragment": tier_on, "why_with_the_fragment": why_on,
            "tier_no_lysis_words": tier_nl,
            "evidence_off_fragment": len(off), "evidence_on_fragment": len(on),
            "channels_off": sorted({i["channel"] for i in off}),
            "channels_on": sorted({i["channel"] for i in on}),
            "called_by_the_contest": fid in survivors,
            "winning_subject": survivors.get(fid, {}).get("subject"),
            "winning_product": survivors.get(fid, {}).get("product"),
            "survivor_class": survivors.get(fid, {}).get("class")})
    by_fid = {r["fragment"]: r for r in rows}

    # --- the arms, re-read per tier -------------------------------------------------
    def rate_table(called: set[str], key: str) -> dict:
        out = {}
        for tier in sorted({r[key] for r in rows}):
            asked = [r for r in rows if r[key] == tier]
            hit = [r for r in asked if r["fragment"] in called]
            out[tier] = {"asked": len(asked), "called": len(hit),
                         "rate": round(len(hit) / len(asked), 6) if asked else None}
        asked_clean = [r for r in rows if r[key] in CLEAN]
        hit_clean = [r for r in asked_clean if r["fragment"] in called]
        out["clean (both strata)"] = {
            "asked": len(asked_clean), "called": len(hit_clean),
            "rate": round(len(hit_clean) / len(asked_clean), 6) if asked_clean else None}
        out["every tier"] = {"asked": len(rows), "called": len(called),
                             "rate": round(len(called) / len(rows), 6)}
        return out

    baseline = set(survivors)
    phage = calls["arms"]["nonrefseq_dsDNAphage_b1500"]
    phage_base = phage["contest_baseline_called"]
    arms: dict[str, dict] = {}
    rules = {"the region contest (the baseline)": set()}
    for name, sub in arm["arms"].items():
        rules[name] = set(sub.get("lost", []))
    for name, lost in rules.items():
        called = baseline - lost
        pl = phage["arms"].get(name, {}).get("lost", []) if name in phage["arms"] else []
        arms[name] = {
            "note": arm["arms"].get(name, {}).get("note", ""),
            "called_every_tier": len(called),
            "phage_fragments_lost": len(pl) if name in phage["arms"] else None,
            "phage_of_asked": phage_base,
            "by_tier": rate_table(called, "tier"),
            "by_tier_with_the_fragment": rate_table(called, "tier_with_the_fragment"),
            "by_tier_no_lysis_words": rate_table(called, "tier_no_lysis_words")}

    # --- geNomad's own calls on the same fragments, with the circularity named ------
    genomad = None
    if args.genomad_fragments:
        gp = args.genomad_fragment_prefix
        gcalls = {r["seq_name"].split()[0] for r in
                  tsv(args.genomad_fragments / f"{gp}_summary" / f"{gp}_virus_summary.tsv")}
        genomad = {
            "called": len(gcalls), "by_tier": rate_table(gcalls & set(frags), "tier"),
            "the_circularity": "the tiers are defined partly with geNomad's own marker "
                               "annotation and provirus boundaries, so removing the "
                               "records it flags drives this number towards zero BY "
                               "CONSTRUCTION. It is reported to show the direction, never "
                               "as a comparison.",
            "reproduces_published": {"expected_share": 0.006,
                                     "got_share": round(len(gcalls) / len(frags), 6)}}

    # --- the controls ---------------------------------------------------------------
    def hallmark_share(path: Path | None) -> dict | None:
        if not path or not path.exists():
            return None
        d = json.loads(path.read_text())
        return {k: v for k, v in d.items() if k != "hits"}

    pp_in_set = collections.Counter(r["pp_class"] for r in rows)
    def hallmark_rate(pred) -> dict:
        sel = [r for r in rows if pred(r)]
        with_h = [r for r in sel if any(
            c in ("pfam_hallmark", "ncbi_structural", "genomad_virus_hallmark")
            for c in r["channels_off"] + r["channels_on"])]
        return {"records": len(sel), "with_a_virion_hallmark": len(with_h),
                "share": round(len(with_h) / len(sel), 4) if sel else None}

    controls = {
        "C1_the_instrument_must_separate_two_published_classes": {
            "P-P class in this negative set": hallmark_rate(
                lambda r: r["pp_class"] == "P-P"),
            "Plasmid class in this negative set": hallmark_rate(
                lambda r: r["pp_class"] == "Plasmid"),
            "absent from the catalogue": hallmark_rate(
                lambda r: r["pp_class"] == "absent"),
            "what_it_can_fail_at": "if the hallmark channels read the same on the "
                                   "catalogue's P-P class and its Plasmid class, they are "
                                   "not measuring virion content and the tiering rests on "
                                   "the catalogue alone."},
        "C2_the_positive_control_real_phages": hallmark_share(args.phage_hallmarks),
        "C3_the_shuffled_null": hallmark_share(args.shuffled_hallmarks),
        "C4_the_reproduction_check": {
            "published_survivors": len(survivors), "found_in_the_regenerated_draw":
                len(set(survivors) & set(frags)), "fragments_regenerated": len(frags)},
        "C5_denominators": {t: v["asked"] for t, v in
                            arms["the region contest (the baseline)"]["by_tier"].items()},
    }

    # --- P3: where the 15 virion-gene survivors landed ------------------------------
    p3 = collections.Counter(
        by_fid[f]["tier"] for f, v in survivors.items() if v.get("class") == "virion_gene")
    # --- P4: enrichment of calls in the non-clean tiers -----------------------------
    clean_rows = [r for r in rows if r["tier"] in CLEAN]
    dirty_rows = [r for r in rows if r["tier"] not in CLEAN]
    def share(rs):
        return (sum(1 for r in rs if r["called_by_the_contest"]) / len(rs)) if rs else None
    enrich = {"clean": share(clean_rows), "not clean": share(dirty_rows),
              "ratio": round(share(dirty_rows) / share(clean_rows), 3)
              if clean_rows and dirty_rows and share(clean_rows) else None}

    man = {
        "seed": args.seed,
        "declaration": {"path": provenance.rel(args.declaration),
                        "sha256": sha256(args.declaration)},
        "inputs": {"fragments": str(args.fragments), "records": str(args.records),
                   "calls": provenance.rel(args.calls),
                   "calls_sha256": sha256(args.calls)},
        "evidence_census": {"channels": dict(census["channels"]),
                            "inputs": census["inputs"],
                            "records_with_any_evidence": len(ev)},
        "pp_classes_in_this_negative_set": dict(pp_in_set),
        "tier_census": dict(collections.Counter(r["tier"] for r in rows)),
        "tier_census_with_the_fragment": dict(
            collections.Counter(r["tier_with_the_fragment"] for r in rows)),
        "tier_census_no_lysis_words": dict(
            collections.Counter(r["tier_no_lysis_words"] for r in rows)),
        "channel_census_off_fragment": dict(collections.Counter(
            c for r in rows for c in r["channels_off"])),
        "channel_census_on_fragment": dict(collections.Counter(
            c for r in rows for c in r["channels_on"])),
        "arms": arms,
        "genomad": genomad,
        "controls": controls,
        "P3_virion_gene_survivors_by_tier": dict(p3),
        "P4_enrichment": enrich,
    }
    if args.fresh_calls:
        fresh = json.loads(args.fresh_calls.read_text())["arms"]["neg_plasmid_b1500"]
        fs = set(fresh["strata_of_the_contest_survivors"]["per_contig"])
        man["fresh_search_comparison"] = {
            "fresh_asked": fresh["asked"], "fresh_called": fresh["contest_baseline_called"],
            "committed_called": len(baseline),
            "in_both": len(fs & baseline), "fresh_only": sorted(fs - baseline),
            "committed_only": sorted(baseline - fs),
            "what_a_difference_means": "the two runs searched the same fragments against "
                                       "the same index and comparator from different "
                                       "containers; a non-empty difference is a "
                                       "reproduction defect and is reported, not resolved."}

    man["seconds"] = round(time.time() - t0, 1)
    man["provenance"] = provenance.provenance(__file__)
    (args.out / f"plasmid_ambiguity_s{args.seed}.json").write_text(
        json.dumps(man, indent=2, sort_keys=True) + "\n")
    with (args.out / "tiers.tsv").open("w") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(["fragment", "accession", "record_len", "frag_start", "pp_class",
                    "in_refseq_viral", "tier", "tier_with_the_fragment",
                    "channels_off_fragment", "channels_on_fragment",
                    "called_by_the_contest", "survivor_class", "winning_product", "why"])
        for r in rows:
            w.writerow([r["fragment"], r["accession"], r["record_len"], r["frag_start"],
                        r["pp_class"], int(r["in_refseq_viral"]), r["tier"],
                        r["tier_with_the_fragment"], ",".join(r["channels_off"]),
                        ",".join(r["channels_on"]), int(r["called_by_the_contest"]),
                        r["survivor_class"] or "", (r["winning_product"] or "")[:60],
                        " | ".join(r["why"])[:300]])
    print(json.dumps({k: man[k] for k in (
        "tier_census", "tier_census_with_the_fragment", "P3_virion_gene_survivors_by_tier",
        "P4_enrichment", "pp_classes_in_this_negative_set")},
        indent=2, sort_keys=True))
    print(json.dumps(man["arms"]["the region contest (the baseline)"]["by_tier"], indent=2))


if __name__ == "__main__":
    main()
