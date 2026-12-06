#!/usr/bin/env python3
"""Read the viral calls out of a removal-evidence table. One implementation, two callers.

WHAT A VIRAL CALL IS HERE. A contig whose tier-1 removal was justified by a protein hit, at
the run's own operating point, against an index `reference_classes.json` declares of a viral
class. Nothing is searched, nothing new is thresholded, and nothing extra is subtracted: the
hit already happened and already removed the contig, and this reads it instead of discarding
it.

WHY IT IS A MODULE AND NOT A BLOCK IN `classify_contigs.py`. Two callers need it and the repo
has twice paid for the second writer not knowing what the first was fixing:

  - `classify_contigs.py` emits the calls beside the split it writes, at the moment of the
    search, so a fresh run reports them without a second pass;
  - the `viralcalls` driver stage reads a committed `removal_evidence.tsv`, which is what
    lets the fix be applied to runs that are already on disk - the five production runs and
    `results/holdout_cascade/` - without re-running a cascade whose Kraken2 and SILVA
    indexes are 33 GB.

Both go through `calls_from_rows`, so the number in a run directory and the number in a
re-read of its evidence table cannot differ.

WHAT IT REFUSES TO DO. No ordering by distance: ordering by distance is ordering by database
proximity, measured dead on this project's one positive, where identity ordering puts the
withheld genome at the 93.46th percentile of the pile that removed it. No score. No flag. The
output is a list with a census on it and a band label beside each identity, and the band is a
reading rather than a call.
"""
from __future__ import annotations

import argparse
import collections
import csv
import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))

import provenance
import reference_classes
from loud import Preflight

#: The columns a call carries. Subject, distance, extent, and the band as a reading.
CALL_COLUMNS = ["contig", "contig_nt", "index", "index_class", "subject", "pident",
                "aln_aa", "evalue", "bitscore", "query_coverage", "band", "tier"]


#: Minimum share of the viral HSP's span a cellular HSP must cover to contest it, and the
#: bitscore gap the viral hit must win by. BOTH come from the pre-declared production point in
#: `experiments/region_contest.json` - they are not chosen here, and `region_contest.py` is the
#: measurement that fixed them. Importing rather than retyping, for the usual reason: the two
#: copies would drift and only one of them would have a report behind it.
def _contest_params() -> tuple[float, float]:
    import region_contest
    return region_contest.production_point()


#: Arm B's point, from `experiments/false_call_cut.json`'s pre-declared production point.
#: Imported for the same reason as the contest's: a second copy drifts and only one of them
#: has a report behind it.
def _witness_params() -> tuple[float, float]:
    import false_call_cut
    g = false_call_cut.arm_grid("B_subject_witness")["production_point"]
    return float(g["overlap"]), float(g["margin_bits"])


def _row_key(row: dict) -> tuple:
    """What identifies one surviving HSP row, for excluding the winner from its own condition.

    Not object identity: the witness hands back `dict(call, ...)`, so the winning call is a
    different object from the row it came from. Not the subject alone either - one index
    protein can win over two regions of a contig, and keying on the subject would drop both
    from the condition.
    """
    return (row.get("index"), row.get("subject"), row.get("qstart"), row.get("qend"),
            row.get("sstart"), row.get("send"), row.get("bitscore"))


def _subject_witnessed(call: dict, subject_cellular: dict) -> dict | None:
    """Does the matched part OF THE SUBJECT have a better cellular explanation?

    WHY THIS IS A DIFFERENT QUESTION FROM THE CONTEST. The contest asks whether anything
    explains the called region of the CONTIG better. It cannot see that the viral protein
    the contig matched is itself a cellular protein carrying a viral accession number -
    ubiquitin, elongation factor 2, a ribosomal protein L19p deposited in an *E. coli*
    phage. `results/false_call_cut/` censused the contest's 110 survivors on real
    Kraken2-named background and found that class is most of what is left, which is what
    this rule reaches: 1.561% -> 0.454%, 110 calls to 32, with every ladder rung identical
    to the contest in all / RNA / DNA on both the in-index and held-out arms, the withheld
    genome of `results/holdout_cascade/` kept at its published numbers, the shuffled null
    at 0 and no loss on any of three positive sets.

    IT COMPARES AGAINST THE CONTIG'S OWN BITSCORE, not against a database property, so it
    cannot refuse a whole family outright; and it reads the subject's own span, so a viral
    protein with one cellular domain and one genuinely viral domain is refused only where
    the contig matched the cellular part.

    Returns the call annotated with what it survived, or None. A call with no recorded
    subject span cannot be witnessed and STANDS, recorded as such - the same reasoning as
    the contest's: an evidence table written before `sstart`/`send` existed must not
    silently become one where nothing is ever removed. `subject_cellular` being empty is a
    different thing again and is the caller's to report, because a search that never ran
    and a search that found nothing look identical.
    """
    import false_call_cut
    overlap, margin = _witness_params()
    ss, se = call.get("sstart"), call.get("send")
    if ss is None or se is None:
        return dict(call, subject_witness="no subject span recorded for this row, so the "
                                          "subject could not be witnessed and the call "
                                          "stands")
    shaped = {"subject": call["subject"], "bits": float(call["bitscore"]),
              "ss": min(int(ss), int(se)), "se": max(int(ss), int(se))}
    why = false_call_cut.witness_refuses(shaped, subject_cellular, overlap=overlap,
                                         margin=margin)
    if why is not None:
        return None
    return dict(call, subject_witness="no better cellular explanation of the subject's own "
                                      "matched span")


def _region_contested(call: dict, rivals: list[dict]) -> dict | None:
    """Does a CELLULAR hit explain this call's region better? If so, it is not a viral call.

    WHY. `results/bench_matched/` measured the viral route firing on 17.53% of real contigs
    Kraken2 placed outside Viruses against geNomad's 0.16%, and that no point on a 6x10
    bitscore-by-coverage grid reaches a competitor's rate, because a distant real virus and a
    shared protein domain sit at the same identity. `results/region_contest/` measured why:
    for 92.5% of those calls a cellular protein explained the same REGION better, at a median
    bitscore margin of 109. Asking that question takes the rate to 1.56% with every ladder
    rung - in-index and held out, RNA and DNA - identical before and after, and the withheld
    genome of `results/holdout_cascade/` kept at its published 66.5% / 620 aa / 812 bits.

    THE RIVALS MUST BE CELLULAR, NOT MERELY NON-VIRAL-INDEX. `reference_classes` is consulted
    per row. A viral index's rows are never rivals: the contest would be virus-against-virus
    and whichever index held the nearer relative would decide, which on the ladder costs 58
    points of r20 RNA retention (that is the control arm, and it is why the rule is reported
    with it).

    Returns the call, annotated with what it beat, or None with the reason recorded by the
    caller. A call with no recorded span cannot be contested and stands - stated, because an
    evidence table written before `qstart`/`qend` existed must not silently become a table
    where nothing is ever removed.
    """
    overlap, margin = _contest_params()
    qs, qe = call.get("qstart"), call.get("qend")
    if qs is None or qe is None:
        return dict(call, region_contest="no span recorded for this row, so the region could "
                                        "not be contested and the call stands")
    span = qe - qs + 1
    if span <= 0:
        # A reversed span makes `overlap * span` negative and every rival overlap, which
        # would silently delete the call. Refuse rather than guess: see region_contest.py.
        raise ValueError(f"call on {call['contig']!r} has qstart={qs} > qend={qe}")
    contesting = []
    for r in rivals:
        rs, re_ = r.get("qstart"), r.get("qend")
        if rs is None or re_ is None:
            continue
        ov = max(0, min(qe, int(re_)) - max(qs, int(rs)) + 1)
        if ov >= overlap * span:
            contesting.append(r)
    if not contesting:
        return dict(call, region_contest="no cellular hit over this region")
    best = max(contesting, key=lambda r: float(r["bitscore"]))
    if float(call["bitscore"]) > float(best["bitscore"]) + margin:
        return dict(call, region_contest="the viral hit wins its region",
                    beat_index=best["index"], beat_subject=best["subject"],
                    beat_bitscore=float(best["bitscore"]))
    return None


def calls_from_rows(rows, *, operating_bitscore: float,
                    region_contest: bool = True,
                    subject_cellular: dict | None = None,
                    witness_fallback: bool = True,
                    mobile_families: dict | None = None,
                    virion_families: dict | None = None) -> tuple[list[dict], dict]:
    """Every viral call in an evidence table, with the census that makes zero readable.

    `rows` are dicts with at least `contig`, `route`, `index`, `bitscore` and `pident`;
    the TSV's own columns satisfy that, and so does the in-memory row
    `classify_contigs.py` builds.

    THE CENSUS IS NOT OPTIONAL. An empty call list, a table from a run that searched no
    viral index, and a stage that never ran all produce the same empty file. So the
    returned census says how many contigs were asked, how many were identified, which
    index classes were in play, and whether a call was possible at all.
    """
    classes = {}
    identified, protein_rows = set(), 0
    calls: list[dict] = []
    # Cellular protein rows per contig, which are the rivals in the region contest. Collected
    # in the same pass so the contest reads only what the run already recorded.
    rivals: dict[str, list[dict]] = collections.defaultdict(list)
    for row in rows:
        contig = row["contig"]
        identified.add(contig)
        index = (row.get("index") or "").strip()
        if not index:
            continue
        cls = classes.setdefault(index, reference_classes.reference_class(index))
        if (row.get("route") or "") != "protein":
            continue
        protein_rows += 1
        bits = float(row["bitscore"])
        if cls not in reference_classes.VIRAL_CLASSES:
            if cls == "cellular" and bits >= operating_bitscore:
                rivals[contig].append({
                    "index": index, "subject": row.get("subject")
                    or row.get("subject_or_taxon"), "bitscore": bits,
                    "qstart": row.get("qstart") or None,
                    "qend": row.get("qend") or None})
            continue
        if bits < operating_bitscore:
            continue
        pident = float(row["pident"])
        cov = row.get("query_coverage")
        calls.append({
            "contig": contig,
            "contig_nt": int(row["contig_nt"]) if row.get("contig_nt") else None,
            "index": index, "index_class": cls,
            "subject": row.get("subject") or row.get("subject_or_taxon"),
            "pident": pident, "aln_aa": row.get("aln_aa"), "evalue": row.get("evalue"),
            "bitscore": bits,
            "query_coverage": float(cov) if cov not in (None, "") else None,
            "band": reference_classes.band(pident),
            "tier": row.get("tier"),
            "qstart": int(row["qstart"]) if row.get("qstart") not in (None, "") else None,
            "qend": int(row["qend"]) if row.get("qend") not in (None, "") else None,
            "sstart": int(row["sstart"]) if row.get("sstart") not in (None, "") else None,
            "send": int(row["send"]) if row.get("send") not in (None, "") else None,
        })

    # The region contest, before the one-call-per-contig reduction: a call removed here is
    # removed because a cellular protein explains its region better, not because another
    # viral row outscored it.
    contest_census = collections.Counter()
    surviving = []
    for call in calls:
        if not region_contest:
            contest_census["not applied on this run"] += 1
            surviving.append(call)
            continue
        kept_call = _region_contested(call, rivals.get(call["contig"], []))
        if kept_call is None:
            contest_census["removed: a cellular hit explains the region better"] += 1
        else:
            contest_census[kept_call["region_contest"]] += 1
            surviving.append(kept_call)
    calls = surviving

    # One call per contig, and ARM B inside that reduction rather than after it.
    #
    # WHY THE WITNESS IS ASKED MORE THAN ONCE PER CONTIG. It used to be asked about the
    # argmax alone: reduce to the best-scoring surviving row, then witness that one row, so a
    # contig whose best row named a subject with a better cellular explanation was dropped
    # WHOLE and every other row the contest had passed was never asked about.
    # `results/dna_gap/` measured what that costs, and it is not evenly spread: both gates
    # ask whether a CELLULAR protein explains the sequence better, a phage or a polinton or a
    # giant virus shares genes with cellular life, and an RNA virus hands the search one
    # polyprotein with no cellular counterpart. So the whole bill was charged to DNA -
    # 12.5 points of DNA retention at 20-30% amino-acid identity against 0.0 of RNA.
    #
    # Refusing a ROW instead of a contig recovers 2 of 160 panel genomes at the band tier and
    # 3 at id25, loses NOTHING at any of four tiers, leaves the shuffled null at 0 on five
    # seeds, and costs ONE contig in two thousand of real non-viral background: 0.50% ->
    # 0.55%. It is not the genome-level agreement rule SPEC 11.23 killed or the corroboration
    # rule 11.26 killed - both of those ADD a requirement and cost sensitivity, while this
    # adds none and can only move a contig from refused to called.
    #
    # IT HAS TWO MECHANISMS AND ONLY ONE WAS PREDICTED: the surviving rows are per HSP, not
    # per non-overlapping region, so the fallback reaches another region of the contig OR
    # another index protein over the SAME region. `results/dna_gap/mechanism.json` records
    # which fired for each genome it moved; the RNA one was the second.
    #
    # A census either way: "the witness did not run" and "the witness removed nothing" are
    # different facts and an empty count cannot tell them apart.
    by_contig_rows: dict[str, list[dict]] = collections.defaultdict(list)
    for call in calls:
        by_contig_rows[call["contig"]].append(call)
    for rows_ in by_contig_rows.values():
        rows_.sort(key=lambda c: -c["bitscore"])

    witness_census = collections.Counter()
    if subject_cellular is None:
        kept = [rows_[0] for _, rows_ in sorted(by_contig_rows.items())]
        witness_census["not applied on this run: no subject-side search was supplied"] = \
            len(kept)
    else:
        kept = []
        for contig in sorted(by_contig_rows):
            rows_ = by_contig_rows[contig] if witness_fallback \
                else by_contig_rows[contig][:1]
            refused = 0
            for call in rows_:
                k = _subject_witnessed(call, subject_cellular)
                if k is None:
                    refused += 1
                    continue
                witness_census[k["subject_witness"]] += 1
                if refused:
                    witness_census["kept on a later surviving row after the best was "
                                   "refused"] += 1
                kept.append(k)
                break
            else:
                # The key is unchanged from before the fallback existed, so every reader of
                # this census - results/false_call_cut/'s tables, the stage's own manifest -
                # keeps working, and under the fallback it reads "every surviving row's
                # subject had one" rather than "the best row's did". `rows refused by the
                # witness` beside it is what separates the two.
                witness_census["removed: the subject has a better cellular explanation"] += 1
            if refused:
                witness_census["rows refused by the witness"] += refused

    # ---- THE FOURTH STAGE: the mobile-gene gate (results/mobile_gene_gate/,
    # results/mobile_gate_distant/, SPEC 4.5).
    #
    # `mobile_families` is None when the run did not stage the profile libraries, and that
    # is a census line rather than a silent pass: a run that could not apply the rule and a
    # run where the rule removed nothing produce the same call file, which is the defect
    # the witness's own "not applied on this run" line exists for and which this repo has
    # published once already.
    #
    # APPLIED AFTER THE WITNESS AND NOT INSTEAD OF IT, because that is the population it
    # was measured on. results/mobile_gene_gate/ F7 reads 58 removals when the same rule is
    # applied to the contest survivors against 30 after the witness, so the two are
    # different arms and only the second has a cost measured against real phages.
    gate_census = collections.Counter()
    if mobile_families is None:
        gate_census["not applied on this run: no profile library was staged"] = len(kept)
    else:
        virion_families = virion_families or {}
        surviving_gate = []
        for call in kept:
            rows_ = by_contig_rows[call["contig"]]
            if not mobile_families.get(call["subject"]):
                gate_census["kept: no mobile family on the called evidence"] += 1
                surviving_gate.append(call)
                continue
            # THE CONDITION READS THE OTHER SURVIVING ROWS, which is what makes the rule a
            # statement about the CONTIG rather than about the one call. A contig whose
            # other surviving evidence names a virion-carrying subject is kept: the viral
            # claim then rests on something the mobile gene pool does not share.
            #
            # THE WINNING ROW IS EXCLUDED BY ITS FIELDS AND NOT BY OBJECT IDENTITY, because
            # `_subject_witnessed` returns a COPY of the row it passed. `r is not call`
            # therefore reads True for the winner too, which would let a subject carrying
            # both a mobile and a virion family spare its own call - a condition that can
            # only ever weaken the gate, and the kind of control-that-cannot-fail defect
            # this repo has already published once. tests/test_viral_calls.py pins it.
            key = _row_key(call)
            others = [r for r in rows_ if _row_key(r) != key]
            if any(virion_families.get(r["subject"]) for r in others):
                gate_census["kept: a virion family elsewhere on the contig"] += 1
                surviving_gate.append(call)
                continue
            gate_census["removed: the call rests on a shared mobile gene"] += 1
        kept = surviving_gate

    viral_indexes = sorted(i for i, c in classes.items()
                           if c in reference_classes.VIRAL_CLASSES)
    bands = collections.Counter(c["band"] for c in kept)
    pidents = sorted(c["pident"] for c in kept)
    covs = sorted(c["query_coverage"] for c in kept if c["query_coverage"] is not None)
    census = {
        "what_this_is": "contigs whose tier-1 removal was justified by a hit against an "
                        "index of a viral class. The subtraction is unchanged; what "
                        "changes is that it is no longer silent",
        "spec": "SPEC.md 4.5, 5.1",
        "region_contest": {
            "applied": region_contest,
            "params_from": "experiments/region_contest.json, production point",
            "overlap_and_margin": list(_contest_params()) if region_contest else None,
            "rows": dict(contest_census),
            "what_it_is": "a viral row is a call only where it beats the best CELLULAR row "
                          "overlapping its region. results/region_contest/ measures this at "
                          "17.53% -> 1.56% on real Kraken2-named background with every "
                          "ladder rung unchanged; a row with no recorded span cannot be "
                          "contested and stands, which is why that count is reported",
        },
        "subject_witness": {
            "applied": subject_cellular is not None,
            "params_from": "experiments/false_call_cut.json, arm B production point",
            "fallback_to_the_next_surviving_row": witness_fallback,
            "what_the_fallback_is": (
                "the witness refuses a ROW, not a contig: the call is the best surviving "
                "row whose subject it does not refuse, and the contig is refused only when "
                "it refuses every one. results/dna_gap/ measures this at +2 of 160 panel "
                "genomes and +0.05 points of real-background false-call rate, losing "
                "nothing at any tier. With it off, the witness sees the argmax alone, which "
                "is what results/false_call_cut/ and results/distant_range/ measured"),
            "overlap_and_margin": (list(_witness_params())
                                   if subject_cellular is not None else None),
            "subjects_with_a_cellular_search": (len(subject_cellular)
                                                if subject_cellular is not None else 0),
            "rows": dict(witness_census),
            "what_it_is": "a surviving viral call is refused where the best cellular HSP "
                          "over the SUBJECT's own matched span beats the contig's own "
                          "viral bitscore. results/false_call_cut/ measures this at "
                          "1.56% -> 0.45% on real Kraken2-named background with every "
                          "ladder rung identical to the contest; a row with no recorded "
                          "subject span cannot be witnessed and stands, which is why that "
                          "count is reported",
        },
        "mobile_gene_gate": {
            "applied": mobile_families is not None,
            "params_from": "experiments/mobile_gene_gate.json, the production point "
                           "S_mobile_strict_Hsubject",
            "subjects_with_a_mobile_family": (len(mobile_families)
                                              if mobile_families is not None else 0),
            "subjects_with_a_virion_family": (len(virion_families or {})
                                              if mobile_families is not None else 0),
            "rows": dict(gate_census),
            "what_it_is": "a surviving, witnessed viral call is refused where the winning "
                          "HSP's viral SUBJECT carries a mobile-element Pfam family at the "
                          "curators' own gathering cutoff and no other surviving row on "
                          "the contig names a virion-carrying subject. It is an ABSTENTION "
                          "about the CLASS OF EVIDENCE a call rests on, never a "
                          "plasmid-versus-phage classifier: a plasmid's transposase and a "
                          "phage's are the same Pfam family by construction",
            "what_it_costs": "results/mobile_gene_gate/ measures 30 of 137 plasmid "
                             "fragment calls removed (13.77% -> 10.75%, 10.94% -> 7.52% "
                             "on the adjudicable tier) for 2 of 238 real dsDNA phage "
                             "fragment calls and 1 of 910 whole genomes; "
                             "results/mobile_gate_distant/ measures the same cost with "
                             "relatives REMOVED at 0.795% of phage calls at id35 and "
                             "0.683% at id25, 0 of 35 phage genomes at every tier",
            "what_it_does_not_claim": "nothing about the archaeal arm: the one genome the "
                                      "gate loses at distance is NC_028256.1 "
                                      "Betaguttavirus kodakarajimaense, refused on "
                                      "Phage_integr_3 at 23.4% identity "
                                      "(results/mobile_gate_distant/ 4)",
        },
        "operating_bitscore": operating_bitscore,
        "contigs_identified": len(identified),
        "protein_rows": protein_rows,
        "contigs_called_viral": len(kept),
        "rows_before_one_per_contig": len(calls),
        "frac_of_identified": (round(len(kept) / len(identified), 6)
                               if identified else None),
        "index_classes": dict(sorted(classes.items())),
        "indexes_a_call_could_come_from": viral_indexes,
        "no_viral_index_in_this_table": not viral_indexes,
        "why_that_is_recorded": "zero calls from a table that searched a viral index and "
                                "zero calls from a table that could not produce one look "
                                "identical in the output",
        "by_band": dict(sorted(bands.items())),
        "identity_percent_quartiles": ([pidents[len(pidents) // 4],
                                        pidents[len(pidents) // 2],
                                        pidents[3 * len(pidents) // 4]]
                                       if pidents else None),
        "query_coverage_quartiles": ([covs[len(covs) // 4], covs[len(covs) // 2],
                                      covs[3 * len(covs) // 4]] if covs else None),
        "band_warning": reference_classes.band_warning(),
        "what_it_does_not_claim": "the subject is the nearest NAMED relative in a name "
                                  "test, not an identification, and what a record IS is a "
                                  "different axis from what it INFECTS (SPEC 5.2). No "
                                  "host, no threat, no importance",
        "ordering": "input order. Ordering by distance is ordering by database proximity, "
                    "which is dead by measurement: identity ordering puts the one known "
                    "withheld genome at the 93.46th percentile of the pile that removed it",
    }
    return kept, census


def write_calls(path: Path, calls: list[dict]) -> None:
    with open(path, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=CALL_COLUMNS, delimiter="\t",
                           extrasaction="ignore")
        w.writeheader()
        for call in calls:
            w.writerow({k: ("" if call.get(k) is None else call.get(k))
                        for k in CALL_COLUMNS})


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--evidence", type=Path, required=True,
                    help="a removal_evidence.tsv written by classify_contigs.py")
    ap.add_argument("--out", type=Path, required=True)
    ap.add_argument("--operating-bitscore", type=float, default=50.0,
                    help="the same floor the removal used. Not a new threshold: a row is "
                         "a call because it already cleared this and removed the contig")
    ap.add_argument("--seed", type=int, default=1,
                    help="unused: the input is a committed table, but the repo requires it")
    ap.add_argument("--preflight", action="store_true")
    args = ap.parse_args()

    # The vocabulary is resolved before any row is read, so an index nobody declared is a
    # refusal at preflight rather than after a table has been written. `reference_classes`
    # raises for an undeclared index on purpose: defaulting to background is exactly how
    # the holdout virus was lost, so a new index is declared or the stage refuses.
    pre = Preflight("viral_calls.py")
    pre.file(args.evidence, "removal evidence")
    pre.file(reference_classes.CLASSES, "the reference-class declarations")
    if args.evidence and Path(args.evidence).exists():
        with Path(args.evidence).open() as fh:
            seen = {row["index"] for row in csv.DictReader(fh, delimiter="\t")
                    if row.get("index")}
        for index in sorted(seen):
            try:
                reference_classes.reference_class(index)
            except reference_classes.UnknownReference as exc:
                pre.require(False, str(exc))
    pre.done(args.preflight)
    args.out.mkdir(parents=True, exist_ok=True)

    with args.evidence.open() as fh:
        rows = list(csv.DictReader(fh, delimiter="\t"))
    if not rows:
        raise SystemExit(f"{args.evidence} has no rows: that is 'no evidence table', not "
                         f"'no calls'")
    calls, census = calls_from_rows(rows, operating_bitscore=args.operating_bitscore)
    write_calls(args.out / "viral_calls.tsv", calls)
    census["evidence_file"] = str(args.evidence)
    census["seed"] = args.seed
    census["reference_class_provenance"] = reference_classes.provenance_fields()
    census["provenance"] = provenance.provenance(__file__)
    (args.out / "viral_calls.json").write_text(
        json.dumps(census, indent=2, sort_keys=True) + "\n")
    # THE PROVENANCE FIELDS ARE AT THE TOP LEVEL, not nested under "provenance". The
    # driver reads `script_sha256` off this manifest to pin the code that produced the
    # stage, and a nested copy reads as absent - which is what it did on the first run of
    # this stage, failing with "its manifest carries no script_sha256". Same shape as
    # `removal_shortlist.py`'s, deliberately.
    (args.out / "viral_calls_manifest.json").write_text(
        json.dumps({"script": "experiments/viral_calls.py",
                    **provenance.provenance(__file__),
                    "seed": args.seed, "evidence": str(args.evidence),
                    "operating_bitscore": args.operating_bitscore,
                    "contigs_called_viral": census["contigs_called_viral"],
                    "parameters": {k: (str(v) if isinstance(v, Path) else v)
                                   for k, v in vars(args).items()},
                    "consulted": [
                        {"role": "removal evidence", "path": str(args.evidence)},
                        {"role": "reference-class declarations",
                         "path": str(reference_classes.CLASSES)}],
                    "reference_class_provenance":
                        reference_classes.provenance_fields()},
                   indent=2, sort_keys=True) + "\n")
    print(json.dumps({k: v for k, v in census.items()
                      if k in ("contigs_identified", "contigs_called_viral",
                               "index_classes", "indexes_a_call_could_come_from",
                               "by_band", "identity_percent_quartiles",
                               "query_coverage_quartiles")}, indent=2))


if __name__ == "__main__":
    main()
