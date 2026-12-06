"""The mobile-gene gate: arm D of `results/plasmid_calls/` with a profile instrument.

READ `experiments/mobile_gene_gate.json` FIRST. The rule, the three levers, the seven
controls, eight numbered predictions and seven failure conditions were committed before a
single Pfam family was selected, and this script's job is to compute them, not to choose
them.

WHY THIS EXISTS AND WHAT IT IS NOT. `results/plasmid_calls/` arm D refused a call whose
winning viral subject's RefSeq *description* names a mobile element: 70 of 188 contest
survivors on the plasmid arm for 6 of 245 real phage fragment calls, 1 of 911 whole
genomes. That is the only exchange rate on this arm above the already-shipped witness's,
and it was declared unshippable for one reason - it is a name test on a description field,
so it cannot travel to a subject annotated `hypothetical protein`, and nothing conditions
it on whether the contig looks like a virion. This replaces the name test with Pfam-A
families at each family's own curated gathering cutoff, and adds that condition.

It is NOT a plasmid-versus-phage classifier and cannot be one. A family-level test is
strictly LESS discriminating than the sequence-level arms `results/plasmid_calls/` killed:
a plasmid's transposase and a phage's transposase are in the same Pfam family by
construction. What the gate does is refuse to make a viral claim on an evidence CLASS - a
gene the mobile pool shares - which is a statement about what hapax knows, not about what
the sequence is.

THREE THINGS INHERITED RATHER THAN RETYPED, each because a copy of it was a bug once:
  * the virion family selection and the gathering-cutoff scan come from
    `plasmid_evidence.select_hallmarks` and `plasmid_evidence.scan`, imported, so the
    evidence this gate conditions on is the same instrument `results/plasmid_ambiguity/`
    calibrated at 94.25% on 400 real phage records and 0 on a shuffled twin;
  * the contest, the witness and the call construction come from `region_contest` and
    `plasmid_calls`, imported, so the baseline this gate is applied to is the shipped
    route and not a re-implementation of it;
  * the split rule - a family matching both word lists is VIRION, never mobile - exists
    because geNomad's hallmark flag counted `DNA invertase Pin` and `Transposase` as viral
    evidence, which would have removed from `results/plasmid_ambiguity/`'s clean tier the
    very fragments hapax calls, for the same gene.
"""

from __future__ import annotations

import argparse
import collections
import json
import random
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))

import false_call_cut as fcc  # noqa: E402
import plasmid_calls as pc  # noqa: E402
import plasmid_evidence as pe  # noqa: E402
import provenance  # noqa: E402
import region_contest as rc  # noqa: E402
import search_hits  # noqa: E402

# THE TWO LIBRARIES ACTUALLY SEARCHED. The declared breadths are nested, so one widest
# mobile library is searched and every set is a filter on the family names of its hits.
# An earlier version of this script searched one library per breadth and read them by
# name - which silently picked up a STALE library left in the stage directory by the
# pre-audit selection, and reported audited set sizes from unaudited profiles. Two
# libraries, named here, and the sets live in sets.json beside them.
LIBRARIES = ("virion", "mobile_all")

HERE = Path(__file__).resolve().parent
DECL = HERE / "mobile_gene_gate.json"
AMB_DECL = HERE / "plasmid_ambiguity.json"


def declaration() -> dict:
    """The declared object, or a refusal. An undeclared run has no production point."""
    d = json.loads(DECL.read_text())
    for key in ("the_family_set", "the_rule", "the_controls_each_of_which_can_fail",
                "the_predictions", "the_failure_conditions_declared_before_the_run"):
        if key not in d:
            raise SystemExit(f"{DECL} has no `{key}`: refusing to run an undeclared gate")
    return d


def virion_words() -> list[str]:
    """The virion word list of `plasmid_ambiguity.json`, read from that file.

    Not copied here. `results/plasmid_ambiguity/` is the run that calibrated this list, and
    a second copy of it would be free to drift away from the calibration while still
    quoting it - the same failure the shuffle module exists to stop.
    """
    return list(json.loads(AMB_DECL.read_text())["the_hallmark_words"]["virion_structural"])


# ----------------------------------------------------------------- stage 1: the family set


def select(pfam_gz: Path, out_dir: Path) -> dict:
    """The profile libraries, the set memberships, and the overlap census (C5).

    `select_hallmarks` is a word-boundary match over Pfam-A's own NAME and DESC lines,
    streamed; it already carries the `choline`/`holin` and `tetraspanin`/`spanin` fixes and
    it records which word selected each family. Run twice over the same release: the virion
    list, and the WIDEST mobile list.

    ONE SCAN, SEVERAL SETS. The declared breadths are nested - core in strict in wide - so
    one profile library holding the widest selection is searched and every set is a filter
    on the family names of the hits. Four scans of the same proteins against four nested
    libraries would be the same measurement at four times the cost, and would let the sets
    disagree about a protein for a reason that is not biology.

    THE AUDIT IS APPLIED HERE AND CENSUSED, NEVER FOLDED IN SILENTLY. Amendment A1 of the
    declaration drops 18 families selected in a sense that has nothing to do with DNA
    mobility - sucrose invertases, a chromosome condensin, the TRAM domain, ubiquitin
    conjugation. The unaudited set is kept as a reported variant so that every number can
    be read at both settings.

    THE SPLIT IS APPLIED AFTERWARDS AND CENSUSED. A family that both lists select is
    virion, never mobile, and the overlap goes in the output with its descriptions, because
    a reader has to be able to see what the split moved. Here it moves nothing, and that
    zero is reported rather than dropped.
    """
    decl = declaration()
    fam = decl["the_family_set"]
    amd = decl["the_amendments_to_this_declaration"]
    out_dir.mkdir(parents=True, exist_ok=True)
    strict_words = list(fam["the_words_strict"]["words"])
    wide_words = strict_words + list(fam["the_words_wide"]["words_added"])
    sel_v = pe.select_hallmarks(pfam_gz, virion_words(), out_dir / "virion.hmm")
    sel_m = pe.select_hallmarks(pfam_gz, wide_words, out_dir / "mobile_all.hmm")

    def names_of(words: list[str]) -> set[str]:
        """The families whose matched word is in `words`, from the recorded match."""
        ws = {w.lower() for w in words}
        return {n for n, hit in sel_m["matched_words_by_family"].items()
                if ws & set(hit)}

    drops = set(amd["A1_the_word_audit"]["the_drops_with_their_reason"])
    a2 = amd["A2_the_three_declared_breadths_in_place_of_two"]
    recomb = set(a2["the_recombination_and_repair_families"])
    retro = set(a2["the_retroelement_integrase_families"])
    all_names = set(sel_m["matched_words_by_family"])
    strict_raw = names_of(strict_words)
    for label, named in (("recombination and repair", recomb), ("retroelement", retro)):
        missing = sorted(named - all_names)
        if missing:
            raise SystemExit(f"amendment A2's {label} list names families the selection "
                             f"does not hold: {', '.join(missing)}")
    sets = {
        "mobile_strict_unaudited": strict_raw,
        "mobile_strict": strict_raw - drops,
        "mobile_core": strict_raw - drops - recomb,
        "mobile_strict_no_retro": strict_raw - drops - retro,
        "mobile_wide": all_names - drops,
        "virion": set(_names_from_lines(sel_v["families"])),
    }
    virion_accs = set(sel_v["accessions"])
    overlap = [ln for ln in sel_m["families"] if ln.split("\t")[0] in virion_accs]
    unmatched_drops = sorted(drops - all_names)
    if unmatched_drops:
        raise SystemExit("amendment A1 names families the selection does not hold: "
                         + ", ".join(unmatched_drops))
    (out_dir / "sets.json").write_text(json.dumps(
        {k: sorted(v) for k, v in sets.items()}, indent=1) + "\n")
    return {"models_in_release": sel_m["models_in_release"],
            "pfam_sha256": sel_m["source_sha256"],
            "words": {"strict": strict_words, "wide": wide_words,
                      "virion": virion_words()},
            "selected": {k: len(v) for k, v in sets.items()},
            "the_split_rule_census": {
                "families_selected_by_both_lists": len(overlap),
                "the_overlap_family_by_family": sorted(overlap),
                "what_a_zero_means": amd["A3_the_overlap_census_read_zero"]
                                        ["what_it_means"]},
            "the_audit": {"dropped": sorted(drops),
                          "recombination_and_repair_stratum": sorted(recomb),
                          "retroelement_integrase_stratum": sorted(retro)},
            "families": {k: sorted(v) for k, v in sets.items()},
            "matched_words_by_family": sel_m["matched_words_by_family"]}


def _names_from_lines(lines: list[str]) -> list[str]:
    return [ln.split("\t")[1] for ln in lines]


def _filter_hmm(src: Path, dst: Path, keep: set[str]) -> None:
    """Keep the models whose ACC is in `keep`. Refuses to write an empty library.

    An empty profile library scans cleanly and reads as `nothing in this class anywhere`,
    which is the failure mode `plasmid_evidence.select_hallmarks` raises for and the same
    one `witness_subjects.py` raises for. Same rule here.
    """
    model, acc, n = [], "", 0
    with src.open() as fh, dst.open("w") as out:
        for line in fh:
            model.append(line)
            if line.startswith("ACC "):
                acc = line[4:].strip()
            elif line.startswith("//"):
                if acc in keep:
                    out.writelines(model)
                    n += 1
                model, acc = [], ""
    if not n:
        raise SystemExit(f"{dst} would hold 0 models; an empty library scans cleanly and "
                         f"reads as 'no family of this class anywhere'")


# ------------------------------------------------------------------------ stage 2: the scan


def scan_fasta(faa: Path, hmm: Path, threads: int, label: str) -> dict:
    """`plasmid_evidence.scan` over a FASTA, at the curators' gathering cutoff."""
    seqs = {k.split()[0]: v for k, v in pe.read_fasta(faa)}
    return pe.scan(seqs, hmm, threads, label)


def families_by_protein(scan: dict) -> dict[str, list[str]]:
    return {q: [h["family"] for h in rows] for q, rows in scan.get("hits", {}).items()}


# ------------------------------------------------------------------------ stage 3: the gate


def orfs(fasta: Path) -> dict[str, list[dict]]:
    """Predicted proteins per contig with their nucleotide coordinates (pyrodigal-gv).

    The same caller `results/plasmid_ambiguity/` used for both sides of its hallmark
    control, so a share measured here and a share measured there differ by biology and not
    by gene caller. Coordinates are kept because the query-side arm asks whether a family
    sits ON the called region, which a per-contig answer cannot say.
    """
    import pyrodigal_gv
    finder = pyrodigal_gv.ViralGeneFinder(meta=True)
    out: dict[str, list[dict]] = {}
    for name, seq in pe.read_fasta(fasta):
        n = name.split()[0]
        out[n] = [{"id": f"{n}#{i}", "start": g.begin, "end": g.end,
                   "aa": g.translate()} for i, g in enumerate(finder.find_genes(seq), 1)]
    return out


def _fires(subject_fams: dict, row: dict, which: dict) -> bool:
    return bool(which.get(row["subject"]))


def gate(surv: dict[str, list], kept: set[str], *, mobile: dict, virion: dict,
         orf_fams: dict | None, orf_pos: dict | None, side: str, condition: str,
         virion_orf: dict) -> dict:
    """One arm of the grid, over the calls the shipped route reports.

    `surv` is contig -> surviving contest rows; `kept` is the contigs the subject witness
    keeps. The gate is a FOURTH stage and is applied to `kept` only: applying a rule to
    every rival instead relaxes the cellular side, which `results/plasmid_calls/` records
    as reading 250 calls against a 245 baseline.

    THE WINNING ROW IS THE REPORTED CALL. The cascade reports the best surviving viral HSP
    per contig, so that is the row the subject-side test reads and the region the
    query-side test reads. The condition reads the OTHER rows, which is what makes it a
    statement about the contig rather than about the call.
    """
    removed, reasons = [], collections.Counter()
    for name in sorted(kept):
        rows = sorted(surv[name], key=lambda r: -r["bits"])
        win = rows[0]
        s_fires = bool(mobile.get(win["subject"]))
        q_fires = False
        if orf_fams is not None:
            lo, hi = sorted((win["qs"], win["qe"]))
            for g in (orf_pos or {}).get(name, []):
                if g["end"] >= lo and g["start"] <= hi and orf_fams.get(g["id"]):
                    q_fires = True
                    break
        fires = {"S": s_fires, "Q": q_fires, "S_or_Q": s_fires or q_fires,
                 "S_and_Q": s_fires and q_fires}[side]
        if not fires:
            reasons["kept: no mobile family on the called evidence"] += 1
            continue
        spared = False
        if condition == "Hsubject":
            spared = any(virion.get(r["subject"]) for r in rows[1:])
        elif condition == "Hcontig":
            spared = any(virion_orf.get(g["id"]) for g in (orf_pos or {}).get(name, []))
        if spared:
            reasons["kept: a virion family elsewhere on the contig"] += 1
            continue
        removed.append(name)
        reasons["removed: the call rests on a shared mobile gene"] += 1
    return {"removed": sorted(removed), "n_removed": len(removed),
            "kept": len(kept) - len(removed), "census": dict(reasons)}


SIDES = ("S", "Q", "S_or_Q", "S_and_Q")
CONDITIONS = ("Hnone", "Hsubject", "Hcontig")
BREADTHS = ("mobile_core", "mobile_strict", "mobile_wide", "mobile_strict_unaudited",
            "mobile_strict_no_retro")


def carries(scan: dict, sets: dict, key: str) -> dict[str, list[str]]:
    """protein -> the families of set `key` it carries at the gathering cutoff.

    One scan against the widest library, filtered per set. A protein `carries` a set where
    any of its included hits is a family of that set; the families are kept rather than a
    boolean so the report can say WHICH family refused a call, which is the only way a
    reader can audit one.
    """
    want = set(sets[key])
    out = {}
    for q, rows in scan.get("hits", {}).items():
        fams = [r["family"] for r in rows if r["family"] in want]
        if fams:
            out[q] = fams
    return out


def random_gate(negative: int, positive: int, removed_neg: int, removed_pos: int,
                rng: random.Random, draws: int) -> dict:
    """C6: the size-matched random gate, ACROSS the two arms rather than inside one.

    THE FIRST VERSION OF THIS CONTROL COULD NOT FAIL. It drew `n` calls at random from one
    arm's own call set and counted how many it had drawn, which is `n` by construction: it
    read 49 of 49 on five draws and said nothing. The content claim is not about one arm -
    it is that the gate removes a DIFFERENT FRACTION of a plasmid negative set than of a
    real viral positive set. So the null is: pool both arms' calls, remove the same TOTAL
    number at random, and ask how many land on the positive arm. A gate with no content
    splits them in proportion to the arms' sizes.
    """
    pool = ["n"] * negative + ["p"] * positive
    total = removed_neg + removed_pos
    draws_out = [sum(1 for x in rng.sample(pool, min(total, len(pool))) if x == "p")
                 for _ in range(draws)]
    expected = total * positive / max(1, negative + positive)
    worse = sum(1 for d in draws_out if d <= removed_pos)
    return {"calls_negative": negative, "calls_positive": positive,
            "removed_negative": removed_neg, "removed_positive": removed_pos,
            "total_removed": total, "expected_on_the_positive_arm": round(expected, 2),
            "random_draws_on_the_positive_arm": draws_out,
            "draws_at_or_below_the_measured_cost": worse, "draws": draws,
            "what_a_pass_means": "the measured cost on the positive arm is far below what "
                                 "removing this many calls at random from the two arms "
                                 "pooled would cost; a measured cost inside the draws "
                                 "means the gate is a random cut of its own size"}


def arm_pass(arm: str, names: list[str], viral: dict, rivals: dict, subject_cellular: dict,
             *, mobile_scan: dict, virion_scan: dict, sets: dict,
             orf_mobile_scan: dict | None, orf_virion_scan: dict | None,
             orf_pos: dict | None, operating_bitscore: float, overlap: float,
             margin: float, seed: int, deflines: dict | None = None,
             strata: dict | None = None) -> dict:
    """The baseline, then every arm of the declared grid, over one population.

    THE BASELINE IS THE SHIPPED ROUTE AND IS RECOMPUTED HERE, not read from a committed
    number: the contest at the production point, then the subject witness with the
    row-level fallback. `--expect` asserts the published asked/contest counts against it
    before any grid arm is read, because a gate measured against a baseline that did not
    reproduce is a measurement of the staging.
    """
    surv = pc.calls(names, viral, rivals, overlap=overlap, margin=margin,
                    operating_bitscore=operating_bitscore)
    protein_called = [n for n in names
                      if viral.get(n) and max(v["bits"] for v in viral[n])
                      >= operating_bitscore]
    kept, wcensus = pc.witness_kept(surv, subject_cellular, fallback=True,
                                    overlap=overlap, margin=margin)
    virion_by_protein = carries(virion_scan, sets, "virion")
    # THE VIRION SIDE OF THE CONDITION COMES FROM THE VIRION SCAN. The first version of
    # this function filtered the ORFs' MOBILE-library hits by virion family names, which is
    # empty by construction: Hcontig could never spare a call, and it read exactly equal to
    # Hnone on every arm - a control that cannot fail, which is the defect
    # [[cognate-control-must-be-able-to-fail]] is about. The two scans are separate
    # arguments now and the Hcontig/Hnone difference is a measured quantity.
    virion_orf = (carries(orf_virion_scan, sets, "virion") if orf_virion_scan else {})
    orf_fams = orf_mobile_scan
    out = {"asked": len(names), "protein_tier": len(protein_called),
           "contest_survivors": len(surv), "shipped_route": len(kept),
           "witness_census": wcensus, "arms": {},
           "the_calls_the_shipped_route_reports": sorted(kept)}
    # C2: the mechanism, before any condition.
    out["C2_subjects_carrying_a_mobile_family"] = {}
    winners = {}
    for name in kept:
        winners[name] = max(surv[name], key=lambda r: r["bits"])["subject"]
    for b in BREADTHS:
        m = carries(mobile_scan, sets, b)
        out["C2_subjects_carrying_a_mobile_family"][b] = sum(
            1 for n in kept if m.get(winners[n]))
    out["C1_subjects_carrying_a_virion_family"] = sum(
        1 for n in kept if virion_by_protein.get(winners[n]))
    for b in BREADTHS:
        m = carries(mobile_scan, sets, b)
        m_orf = carries(orf_mobile_scan, sets, b) if orf_mobile_scan else {}
        for side in SIDES:
            if side != "S" and orf_mobile_scan is None:
                continue
            for cond in CONDITIONS:
                if cond == "Hcontig" and orf_virion_scan is None:
                    continue
                key = f"{side}_{b}_{cond}"
                out["arms"][key] = gate(surv, kept, mobile=m, virion=virion_by_protein,
                                        orf_fams={**m_orf, **{}} if m_orf else None,
                                        orf_pos=orf_pos, side=side, condition=cond,
                                        virion_orf=virion_orf)
    # ARM D, ON THE SAME 137. `results/plasmid_calls/` measured the name test on the
    # CONTEST survivors (70 of 188) and the shipped route then removes 51 of those 188, so
    # the published number cannot be compared with a gate applied after the witness. The
    # name test is therefore recomputed here, on the identical call set, with
    # `plasmid_calls.mobile_words()` imported rather than retyped. The cross-tab beside it
    # is the measurement prediction P2 is about: does a profile reach subjects a
    # description does not?
    if deflines is not None:
        words = pc.mobile_words()
        m = carries(mobile_scan, sets, "mobile_strict")
        named, both, name_only, fam_only, neither = set(), 0, 0, 0, 0
        for n in kept:
            d = deflines.get(winners[n], "")
            product = d.split(" ", 1)[1].split(" [")[0] if " " in d else d
            has_name = any(w in product.lower() for w in words)
            has_fam = bool(m.get(winners[n]))
            if has_name:
                named.add(n)
            both += has_name and has_fam
            name_only += has_name and not has_fam
            fam_only += has_fam and not has_name
            neither += not has_name and not has_fam
        out["arms"]["D_name_test_on_the_same_calls"] = {
            "removed": sorted(named), "n_removed": len(named),
            "kept": len(kept) - len(named),
            "census": {"removed: the subject's description names a mobile element":
                       len(named)}}
        out["P2_name_against_family"] = {
            "both": both, "name_only": name_only, "family_only": fam_only,
            "neither": neither, "words": list(words),
            "what_it_answers": "P2 predicted the profile would reach calls the name test "
                               "misses, because 17 of the 80 clean-tier survivors are "
                               "annotated `hypothetical`. `family_only` is that number "
                               "and `name_only` is the price."}
    # THE STRATA. The clean tier of results/plasmid_ambiguity/ is the population this
    # experiment is for; the rate as labelled is reported beside it, never instead of it.
    if strata:
        out["by_tier"] = {}
        for tier, members in strata.items():
            ms = set(members)
            in_tier = {n for n in kept if n in ms}
            out["by_tier"][tier] = {
                "calls_of_the_shipped_route": len(in_tier),
                "removed": {k: len(set(v["removed"]) & in_tier)
                            for k, v in out["arms"].items()}}
    # THE SAME GRID ON THE CONTEST SURVIVORS, i.e. the gate in place of the subject
    # witness rather than after it. Two things need it: arm D's published 70 of 188 is on
    # this population and cannot otherwise be compared, and whether the gate ADDS to the
    # witness or SUBSTITUTES for it is a production question - a rule that removes the
    # calls the witness already removes buys nothing (F7).
    all_surv = set(surv)
    out["before_the_witness"] = {"calls": len(all_surv), "arms": {}}
    for b in BREADTHS:
        m2 = carries(mobile_scan, sets, b)
        m2_orf = carries(orf_mobile_scan, sets, b) if orf_mobile_scan else {}
        for cond in CONDITIONS:
            if cond == "Hcontig" and orf_virion_scan is None:
                continue
            out["before_the_witness"]["arms"][f"S_{b}_{cond}"] = gate(
                surv, all_surv, mobile=m2, virion=virion_by_protein,
                orf_fams=m2_orf or None, orf_pos=orf_pos, side="S", condition=cond,
                virion_orf=virion_orf)
    witness_removed = all_surv - kept
    prod = out["before_the_witness"]["arms"]["S_mobile_strict_Hsubject"]["removed"]
    out["F7_overlap_with_the_witness"] = {
        "the_witness_removes": len(witness_removed),
        "the_gate_before_the_witness_removes": len(prod),
        "both_remove": len(witness_removed & set(prod)),
        "the_gate_alone_and_not_the_witness": len(set(prod) - witness_removed),
        "what_it_answers": "F7 asks whether the gate buys anything the shipped witness "
                           "does not. The overlap is that answer, and it is also the "
                           "production question: a rule whose removals are a subset of "
                           "the witness's is not a fourth stage, it is a second copy of "
                           "the third."}
    # F3, THE DIVERGENCE AXIS, as cheaply as it can honestly be read here. The ladder of
    # results/distant_range/ cannot be re-staged in this container (its background arms are
    # Berlin assembly contigs and data/ is gitignored), so distance is read two other ways:
    # a second index date, run as its own arm, and here - the gate's removal rate against
    # the IDENTITY of the winning HSP. If a gate charges divergence, its removal rate rises
    # as identity falls, and that is visible inside one arm.
    bins = ((0, 30), (30, 50), (50, 70), (70, 90), (90, 101))
    pid = {}
    for name in kept:
        row = max(surv[name], key=lambda r: r["bits"])
        pid[name] = row.get("pident", 0.0)
    out["F3_removal_by_identity_of_the_winning_hsp"] = {}
    for lo, hi in bins:
        members = {n for n in kept if lo <= pid[n] < hi}
        out["F3_removal_by_identity_of_the_winning_hsp"][f"{lo}-{hi}"] = {
            "calls": len(members),
            "removed": {k: len(set(v["removed"]) & members)
                        for k, v in out["arms"].items()}}
    # C7: the mirror. Refuse on a VIRION family, spare on a mobile one.
    m = carries(mobile_scan, sets, "mobile_strict")
    out["C7_the_mirror"] = gate(surv, kept, mobile=virion_by_protein, virion=m,
                                orf_fams=None, orf_pos=None, side="S",
                                condition="Hnone", virion_orf={})
    return out


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--stage", required=True, choices=("select", "scan", "gate"))
    ap.add_argument("--pfam-hmm-gz", type=Path)
    ap.add_argument("--hmm-dir", type=Path, required=True)
    ap.add_argument("--faa", action="append", default=[], help="label=path")
    ap.add_argument("--contigs", action="append", default=[], help="arm=path.fna")
    ap.add_argument("--out", type=Path, required=True)
    ap.add_argument("--threads", type=int, default=4)
    ap.add_argument("--seed", type=int, default=1)
    ap.add_argument("--scans", type=Path, help="scans.json from --stage scan")
    ap.add_argument("--sets", type=Path, help="public_bench_sets.py --out")
    ap.add_argument("--protein", type=Path, help="public_bench_tools.py --out")
    ap.add_argument("--rivals", type=Path, help="where rivals_cellular_name_<arm>.tsv live")
    ap.add_argument("--subject-cellular", type=Path)
    ap.add_argument("--index", default="r222")
    ap.add_argument("--gate-arm", action="append", default=[])
    ap.add_argument("--tiers", type=Path, default=None,
                    help="results/plasmid_ambiguity/tiers.tsv, for the clean-tier split")
    ap.add_argument("--viral-faa", type=Path, default=None,
                    help="the index's own FASTA, for the arm D comparison's descriptions")
    ap.add_argument("--negative-arm", default=None,
                    help="the arm C6 treats as the negative set when pooling for the "
                         "size-matched random gate")
    ap.add_argument("--expect", action="append", default=[],
                    metavar="ARM:ASKED/PROTEIN/CONTEST[/SHIPPED]")
    ap.add_argument("--operating-bitscore", type=float, default=50.0)
    args = ap.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)
    man = {"seed": args.seed, "declaration_sha256": pe.sha256(DECL),
           "provenance": provenance.provenance(Path(__file__))}

    if args.stage == "select":
        if not args.pfam_hmm_gz:
            raise SystemExit("--pfam-hmm-gz is required for --stage select")
        man["the_family_set"] = select(args.pfam_hmm_gz, args.hmm_dir)
        (args.out / "family_set.json").write_text(json.dumps(man, indent=1) + "\n")
        print(json.dumps(man["the_family_set"]["the_split_rule_census"], indent=1))
        print(json.dumps(man["the_family_set"]["selected"], indent=1))
        print(json.dumps(man["the_family_set"]["the_audit"], indent=1))
        return

    if args.stage == "scan":
        out: dict = {}
        for spec in args.faa:
            label, path = spec.split("=", 1)
            out[label] = {k: scan_fasta(Path(path), args.hmm_dir / f"{k}.hmm",
                                        args.threads, f"{label}:{k}")
                          for k in LIBRARIES}
        for spec in args.contigs:
            arm, path = spec.split("=", 1)
            genes = orfs(Path(path))
            (args.out / f"orfs_{arm}.json").write_text(json.dumps(
                {c: [{"id": g["id"], "start": g["start"], "end": g["end"]} for g in gs]
                 for c, gs in genes.items()}) + "\n")
            seqs = {g["id"]: g["aa"] for gs in genes.values() for g in gs}
            out[f"contigs:{arm}"] = {
                k: pe.scan(seqs, args.hmm_dir / f"{k}.hmm", args.threads, f"{arm}:{k}")
                for k in LIBRARIES}
        man["scans"] = out
        (args.out / "scans.json").write_text(json.dumps(man, indent=1) + "\n")
        for label, per in out.items():
            print(label, {k: v.get("proteins_with_a_hallmark") for k, v in per.items()},
                  "of", {k: v.get("queries") for k, v in per.items()})
        return

    # ------------------------------------------------------------------ stage 3: the gate
    sets = json.loads((args.hmm_dir / "sets.json").read_text())
    scans = json.loads(args.scans.read_text())["scans"]
    overlap, margin = rc.production_point()
    subject_cellular = rc.read_hsps(args.subject_cellular, program="diamond_blastp")
    strata = {}
    if args.tiers:
        import csv as _csv
        with args.tiers.open() as fh:
            for row in _csv.DictReader(fh, delimiter="\t"):
                strata.setdefault(row["tier"], []).append(row["fragment"])
        clean = [f for t, fs in strata.items() if t.startswith("clean") for f in fs]
        strata["clean_either"] = clean
    expect = {}
    for spec in args.expect:
        arm, nums = spec.split(":", 1)
        expect[arm] = tuple(int(x) for x in nums.split("/"))
    man.update({"index": args.index, "production_point": {"overlap": overlap,
                "margin_bits": margin}, "operating_bitscore": args.operating_bitscore,
                "rule": declaration()["the_rule"]["the_production_point"]["statement"],
                "sets": {k: len(v) for k, v in sets.items()},
                "subject_cellular": {"path": str(args.subject_cellular),
                                     "subjects_with_a_cellular_hit": len(subject_cellular)},
                "arms": {}})
    for arm in args.gate_arm:
        fa = args.sets / "arms" / f"{arm}.fna"
        if not fa.exists():
            raise SystemExit(f"{fa} is missing")
        names = [ln[1:].split()[0] for ln in fa.open() if ln.startswith(">")]
        viral_tsv = args.protein / f"calls_protein_tier_{args.index}_{arm}.tsv"
        if not viral_tsv.exists():
            raise SystemExit(f"{viral_tsv} is missing: the protein tier has not been run "
                             f"over {arm} at index {args.index}, and the arm would read as "
                             f"zero calls while looking like a measurement")
        viral = rc.read_hsps(viral_tsv)
        rivals_tsv = args.rivals / f"rivals_cellular_name_{arm}.tsv"
        if not rivals_tsv.exists():
            raise SystemExit(f"{rivals_tsv} is missing: without the cellular comparator "
                             f"the contest cannot run and every call would survive it")
        rivals = rc.read_hsps(rivals_tsv)
        orf_pos = orf_mobile = orf_virion = None
        key = f"contigs:{arm}"
        if key in scans:
            orf_pos = json.loads((args.scans.parent / f"orfs_{arm}.json").read_text())
            orf_mobile = scans[key]["mobile_all"]
            orf_virion = scans[key]["virion"]
        res = arm_pass(arm, names, viral, rivals, subject_cellular,
                       mobile_scan=scans[f"subjects:{arm}"]["mobile_all"],
                       virion_scan=scans[f"subjects:{arm}"]["virion"],
                       sets=sets, orf_mobile_scan=orf_mobile,
                       orf_virion_scan=orf_virion, orf_pos=orf_pos,
                       operating_bitscore=args.operating_bitscore, overlap=overlap,
                       margin=margin, seed=args.seed, strata=strata or None,
                       deflines=(pc.deflines(args.viral_faa,
                                             {r["subject"] for rows in viral.values()
                                              for r in rows})
                                 if args.viral_faa else None))
        if arm in expect:
            got = (res["asked"], res["protein_tier"], res["contest_survivors"],
                   res["shipped_route"])[:len(expect[arm])]
            if got != expect[arm]:
                raise SystemExit(
                    f"{arm} does not reproduce the published column: expected "
                    f"{expect[arm]}, got {got}. A gate measured against a baseline that "
                    f"did not reproduce is a measurement of the staging.")
        man["arms"][arm] = res
        print(arm, "asked", res["asked"], "protein", res["protein_tier"], "contest",
              res["contest_survivors"], "shipped", res["shipped_route"])
        for k in ("S_mobile_strict_Hnone", "S_mobile_strict_Hsubject",
                  "S_mobile_strict_Hcontig"):
            if k in res["arms"]:
                print("   ", k, res["arms"][k]["n_removed"])
    # C6, across arms: the negative arm against each positive arm, at every grid point.
    neg = args.negative_arm
    if neg and neg in man["arms"]:
        man["C6_random_gate_across_the_arms"] = {}
        for arm, res in man["arms"].items():
            if arm == neg:
                continue
            rng = random.Random(args.seed)
            man["C6_random_gate_across_the_arms"][arm] = {
                key: random_gate(man["arms"][neg]["shipped_route"], res["shipped_route"],
                                 man["arms"][neg]["arms"][key]["n_removed"],
                                 res["arms"][key]["n_removed"], rng, 200)
                for key in sorted(set(man["arms"][neg]["arms"]) & set(res["arms"]))}
    (args.out / f"mobile_gene_gate_s{args.seed}.json").write_text(
        json.dumps(man, indent=1) + "\n")


GATE_EXTRA = None


if __name__ == "__main__":
    main()
