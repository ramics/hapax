"""The mobile-gene gate at distance: SPEC 12.16's one missing measurement.

READ `experiments/mobile_gate_distant.json` FIRST. The population, the two units, the
distance axis, the rule, the four controls, four predictions and five KILL conditions were
committed before a single genome was fetched, and this script's job is to compute them.

WHY THIS EXISTS. `results/mobile_gene_gate/` (PR #90) measured a gate that takes the
plasmid false-call rate from 13.77% to 10.75% for 2 of 238 real phage fragment calls - the
first rule on that arm above the shipped witness's exchange rate - and SPEC 12.16 holds it
out of production behind exactly one measurement: the same cost at `id35` and `id25`, where
relatives have been REMOVED. The mechanism the gate's own design predicts is that this is
where it should hurt: a divergent phage whose only surviving relative is a transposase is
precisely the call the rule refuses.

WHY THE EARLIER RUN COULD NOT DO IT, AND WHAT IS DIFFERENT HERE. That run recorded the
ladder as un-restageable because `results/distant_range/`'s background arms are Berlin
assembly contigs and `data/` is gitignored with SRA unreachable. That is true and it blocks
the SPECIFICITY arm. It does not block this one: the gate's cost is measured on the
PANEL - 160 real published genomes named in a committed file - and every byte of that comes
from RefSeq and NCBI efetch, both reachable. The benefit side is a plasmid-arm quantity
already measured on a committed negative set. So the question SPEC 12.16 asks is answerable
at $0 and the scope split is declared in this experiment's JSON rather than discovered in
its results.

NOTHING HERE IS A SECOND SPELLING OF AN EXISTING RULE. The tiers, the realised-identity
axis, the route-union removal and the filter-equals-rebuild check come from
`distant_range`; the contest, the witness and the whole gate grid come from
`mobile_gene_gate.arm_pass`; the null arm is `distant_range.write_null_arm`, which calls the
shared `shuffle_control`; search output is parsed
by `search_hits` and `region_contest`. This file fetches sequence, lays out arms, and calls
them. Two spellings of one rule is the bug this repo has paid for most often.
"""

from __future__ import annotations

import argparse
import collections
import gzip
import io
import json
import re
import sys
import time
import urllib.request
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))

import distant_range as dr  # noqa: E402
import mobile_gene_gate as mgg  # noqa: E402
import plasmid_calls as pc  # noqa: E402
import plasmid_evidence as pe  # noqa: E402
import provenance  # noqa: E402
import region_contest as rc  # noqa: E402
import search_hits  # noqa: E402

HERE = Path(__file__).resolve().parent
DECL = HERE / "mobile_gate_distant.json"

#: The tiers run. `id15` is NOT run and the declaration says why: it reads nothing, because
#: 160 of 160 genomes have no findable relative there and translated pairwise search has no
#: significant HSP below ~20% identity. Running it would add a column of zeros that looks
#: like a measurement of the gate.
TIERS = ("none", "self", "id50", "id35", "id25")

#: The declared production point of experiments/mobile_gene_gate.json. The grid is computed
#: in full by `arm_pass`; this is the one key the verdict rests on, named here rather than
#: chosen after the grid exists.
PRODUCTION_ARM = "S_mobile_strict_Hsubject"

FRAGMENT = 1500
EFETCH = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi"


def declared() -> dict:
    return json.loads(DECL.read_text())


# --------------------------------------------------------------------------- the arms

def phage_named(rows: list[dict]) -> list[str]:
    """The headline arm: panel genomes whose ORGANISM NAME contains `phage`.

    A rule over a committed field, not a hand-picked list, and the declaration fixes it
    before the run. The panel's own DNA/RNA word is the GenBank LOCUS molecule word and 4 of
    160 are wrong ([[hapax-panel-type-labels-wrong]]), so this arm is NOT defined as "the
    DNA ones that say phage": it is every phage-named record, with the molecule word
    reported per genome so a reader can see which ones the word misplaces.
    """
    return [r["versioned_accession"] for r in rows
            if "phage" in r["organism"].lower()]


def read_gbff_records(path: Path, wanted: set[str]) -> dict[str, dict]:
    """Per wanted accession: its nucleotide sequence and its CDS translations.

    One pass over the release's gbff, which is the only file that carries both, so the
    genome and the proteins that define its distance come from the SAME record rather than
    from two files that may be of two releases.
    """
    out: dict[str, dict] = {}
    with gzip.open(path, "rt") as fh:
        acc = None
        keep = False
        chunk: list[str] = []
        for line in fh:
            if line.startswith("LOCUS"):
                acc, keep, chunk = None, False, []
            if line.startswith("VERSION"):
                acc = line.split()[1]
                keep = acc in wanted
            if keep:
                chunk.append(line)
            if line.startswith("//") and keep and acc:
                out[acc] = parse_gb(chunk)
                acc, keep, chunk = None, False, []
    return out


def parse_gb(lines: list[str]) -> dict:
    """The nucleotide sequence and the CDS translations of one GenBank record.

    Hand-rolled rather than Biopython because the only two fields needed are ORIGIN and
    /translation, and a parser that reads only what it needs cannot silently reinterpret the
    rest. It asserts the things that would be silent: a translation that never closes its
    quote, and an ORIGIN block that yields no sequence.
    """
    seq_lines, translations, products = [], [], []
    in_origin = False
    i = 0
    cur_product = ""
    while i < len(lines):
        line = lines[i]
        if line.startswith("ORIGIN"):
            in_origin = True
            i += 1
            continue
        if in_origin:
            if line.startswith("//"):
                break
            seq_lines.append(re.sub(r"[^A-Za-z]", "", line))
            i += 1
            continue
        if line.startswith("     CDS "):
            cur_product = ""
        if '/product="' in line:
            cur_product = line.split('/product="', 1)[1].strip().rstrip('"')
        if '/translation="' in line:
            buf = line.split('/translation="', 1)[1].strip()
            while not buf.endswith('"'):
                i += 1
                if i >= len(lines):
                    raise SystemExit("a /translation never closed its quote; the record is "
                                     "truncated and a short protein set would read as a "
                                     "genome with fewer genes")
                buf += lines[i].strip()
            translations.append(buf.rstrip('"').replace(" ", ""))
            products.append(cur_product)
        i += 1
    seq = "".join(seq_lines).upper()
    if not seq:
        raise SystemExit("a record yielded no ORIGIN sequence")
    return {"seq": seq, "proteins": translations, "products": products}


def efetch_gb(acc: str, tries: int = 5) -> dict:
    """One record from NCBI, for a panel accession the current release no longer carries.

    The same route `mobile_gene_gate_plasmid_arm.py` used when Zenodo went down mid-run, and
    for the same reason: the accession is VERSIONED, so what comes back is the record the
    panel named and not a later revision of it.
    """
    url = (f"{EFETCH}?db=nuccore&id={acc}&rettype=gbwithparts&retmode=text")
    last = None
    for attempt in range(tries):
        try:
            with urllib.request.urlopen(url, timeout=180) as fh:
                text = fh.read().decode()
            if "VERSION" not in text:
                raise OSError("no VERSION line in the efetch reply")
            return parse_gb(text.splitlines(keepends=True))
        except Exception as exc:  # noqa: BLE001
            last = exc
            time.sleep(3 * (attempt + 1))
    raise SystemExit(f"efetch failed for {acc}: {last}")


def fragments(seq: str, width: int = FRAGMENT) -> list[str]:
    """Non-overlapping tiles from offset 0; the trailing remainder is DISCARDED.

    Discarded and not padded or kept short: the 238 phage fragment calls this run is
    compared against are 1,500 nt fragments, and a 400 nt tail scored beside them is a
    different operating point of the length-dependent protein tier.
    """
    return [seq[i:i + width] for i in range(0, len(seq) - width + 1, width)]


def cmd_panel(args: argparse.Namespace) -> None:
    rows = dr.panel_rows()
    meta = {r["versioned_accession"]: r for r in rows}
    wanted = set(meta)
    args.out.mkdir(parents=True, exist_ok=True)

    recs = read_gbff_records(args.gbff, wanted) if args.gbff else {}
    from_release = sorted(recs)
    for acc in sorted(wanted - set(recs)):
        recs[acc] = efetch_gb(acc)

    # THE LENGTH ASSERTION IS THE WHOLE POINT OF FETCHING BY VERSIONED ACCESSION. A record
    # whose length does not match the panel's committed field is a different record, and
    # substituting it would move the axis without moving anything visible.
    mismatch = {acc: {"panel": meta[acc]["length"], "fetched": len(r["seq"])}
                for acc, r in recs.items() if len(r["seq"]) != meta[acc]["length"]}
    if mismatch:
        raise SystemExit("length mismatch against the committed panel for "
                         f"{len(mismatch)} accessions: {json.dumps(mismatch, indent=1)}")

    gen = args.out / "panel_genomes.fna"
    frag = args.out / "panel_fragments.fna"
    cds = args.out / "panel_cds.faa"
    frag_of: dict[str, list[str]] = {}
    nprot: dict[str, int] = {}
    with gen.open("w") as g, frag.open("w") as f, cds.open("w") as c:
        for acc in sorted(recs):
            r = recs[acc]
            g.write(f">{acc}\n{r['seq']}\n")
            names = []
            for i, piece in enumerate(fragments(r["seq"]), 1):
                name = f"{acc}|frag{i:04d}"
                names.append(name)
                f.write(f">{name}\n{piece}\n")
            frag_of[acc] = names
            for i, aa in enumerate(r["proteins"], 1):
                c.write(f">lcl|{acc}_prot_p{i}_{i}\n{aa}\n")
            nprot[acc] = len(r["proteins"])

    nulls, null_names = {}, {}
    for seed in range(1, args.null_seeds + 1):
        out = args.out / f"shuffled_s{seed}.fna"
        # THE NULL ARM COMES FROM `distant_range.write_null_arm`, IMPORTED. An earlier
        # version of this file had its own wrapper around the shared shuffle, and
        # tests/test_shuffle_control.py's tripwire failed on its name - correctly: a second
        # spelling of "call the shared module and write the arm" is the thing this repo has
        # paid for twice, and the parent experiment already has the one spelling.
        nulls[f"s{seed}"] = dr.write_null_arm(gen, out, seed)
        # THE ARM'S MEMBERS COME FROM WHAT WAS WRITTEN, not from the panel list. A genome
        # the dinucleotide walk leaves invariant is dropped by the module, and carrying it
        # in the member list would make the null's denominator larger than its FASTA -
        # which reads as a null that was asked and found nothing.
        null_names[f"s{seed}"] = [ln[1:].strip() for ln in out.open()
                                  if ln.startswith(">")]

    members = {
        "panel_genomes": sorted(recs),
        "panel_fragments": [n for acc in sorted(recs) for n in frag_of[acc]],
        "fragments_of": frag_of,
        "proteins_per_genome": nprot,
        "phage_named": phage_named(rows),
        "kind": {acc: meta[acc]["kind"] for acc in sorted(recs)},
        "organism": {acc: meta[acc]["organism"] for acc in sorted(recs)},
        "family": {acc: meta[acc]["family"] for acc in sorted(recs)},
        "length": {acc: len(recs[acc]["seq"]) for acc in sorted(recs)},
        "shuffled": null_names,
    }
    (args.out / "members.json").write_text(json.dumps(members, indent=1) + "\n")
    man = {"script": "experiments/mobile_gate_distant.py panel", "seed": args.seed,
           "declaration_sha256": pe.sha256(DECL),
           "panel_sha256": pe.sha256(dr.PANEL),
           **provenance.provenance(Path(__file__)),
           "census": {
               "panel_accessions": len(recs),
               "from_the_release_gbff": len(from_release),
               "from_ncbi_efetch": len(recs) - len(from_release),
               "release_gbff": str(args.gbff) if args.gbff else None,
               "release_gbff_sha256": pe.sha256(args.gbff) if args.gbff else None,
               "genomes_written": len(recs),
               "fragments_written": len(members["panel_fragments"]),
               "cds_proteins_written": sum(nprot.values()),
               "phage_named": len(members["phage_named"]),
               "length_mismatches": 0,
           },
           "nulls": nulls}
    (args.out / "panel_manifest.json").write_text(json.dumps(man, indent=1) + "\n")
    print(json.dumps(man["census"], indent=1))


# --------------------------------------------------------------------------- the gate

def cmd_gate(args: argparse.Namespace) -> None:
    members = json.loads((args.panel / "members.json").read_text())
    sets = json.loads((args.hmm_dir / "sets.json").read_text())
    scans = json.loads(args.scans.read_text())["scans"]
    overlap, margin = rc.production_point()
    filters = dr.tier_filters(args.panel_hits, args.genome_hits)
    subject_cellular = rc.read_hsps(args.subject_cellular, program="diamond_blastp")

    mobile_scan = scans["subjects"]["mobile_all"]
    virion_scan = scans["subjects"]["virion"]

    mobile_by_subject = mgg.carries(mobile_scan, sets, "mobile_strict")
    viral_paths = dict(spec.split("=", 1) for spec in args.viral_hits)
    rival_paths = dict(spec.split("=", 1) for spec in args.cellular_hits)
    arm_names = {
        "panel_genomes": members["panel_genomes"],
        "panel_fragments": members["panel_fragments"],
    }
    for seed in range(1, args.null_seeds + 1):
        arm_names[f"shuffled_s{seed}"] = members["shuffled"][f"s{seed}"]

    # THE AXIS, per tier, from the imported function. Read before any gate number so that
    # what the tier DID can be stated beside what the gate cost.
    axis = {}
    for tier in TIERS:
        axis[tier] = dr.realised_identity(args.panel_hits, filters[tier], {}, None,
                                          members["proteins_per_genome"])

    result: dict = {"tiers": {}, "axis": axis,
                    "index_proteins_removed": {t: len(filters[t]) for t in TIERS}}
    for tier in TIERS:
        removed = filters[tier]
        per_arm = {}
        for arm, names in arm_names.items():
            viral = dr.filtered_hsps(Path(viral_paths[arm]), removed, {}, None)
            rivals = rc.read_hsps(Path(rival_paths[arm]))
            per_arm[arm] = mgg.arm_pass(
                arm, names, viral, rivals, subject_cellular,
                mobile_scan=mobile_scan, virion_scan=virion_scan, sets=sets,
                orf_mobile_scan=None, orf_virion_scan=None, orf_pos=None,
                operating_bitscore=args.operating_bitscore, overlap=overlap,
                margin=margin, seed=args.seed)
            # WHICH FAMILY REFUSED WHICH CALL. `mobile_gene_gate.carries` keeps the family
            # names rather than a boolean for exactly this reason - a refusal a reader
            # cannot attribute to a family cannot be audited, and the audit behind PR #90
            # found five wrong families by reading the list. Recorded where the rows are
            # live rather than recomputed in the report step.
            per_arm[arm]["the_removals_in_detail"] = removal_detail(
                per_arm[arm]["arms"][PRODUCTION_ARM]["removed"], viral, rivals,
                mobile_by_subject, overlap=overlap, margin=margin,
                operating_bitscore=args.operating_bitscore)
        result["tiers"][tier] = per_arm

    man = {"script": "experiments/mobile_gate_distant.py gate", "seed": args.seed,
           "declaration_sha256": pe.sha256(DECL),
           "panel_sha256": pe.sha256(dr.PANEL),
           "gate_declaration_sha256": pe.sha256(HERE / "mobile_gene_gate.json"),
           "production_arm": PRODUCTION_ARM,
           "production_point": {"overlap": overlap, "margin_bits": margin},
           "operating_bitscore": args.operating_bitscore,
           "sets": {k: len(v) for k, v in sets.items()},
           **provenance.provenance(Path(__file__))}
    args.out.mkdir(parents=True, exist_ok=True)
    (args.out / "gate.json").write_text(json.dumps(result, indent=1) + "\n")
    (args.out / "gate_manifest.json").write_text(json.dumps(man, indent=1) + "\n")
    for tier in TIERS:
        g = result["tiers"][tier]["panel_fragments"]
        print(tier, "fragments: shipped", g["shipped_route"],
              "gate removes", g["arms"][PRODUCTION_ARM]["n_removed"],
              "| genomes: shipped",
              result["tiers"][tier]["panel_genomes"]["shipped_route"],
              "gate removes",
              result["tiers"][tier]["panel_genomes"]["arms"][PRODUCTION_ARM]["n_removed"])


def removal_detail(removed: list[str], viral: dict, rivals: dict,
                   mobile_by_subject: dict, *, overlap: float, margin: float,
                   operating_bitscore: float) -> dict:
    """Per refused call: the winning subject, its identity, and the families that fired."""
    surv = pc.calls(removed, viral, rivals, overlap=overlap, margin=margin,
                    operating_bitscore=operating_bitscore)
    out = {}
    for name in removed:
        rows = surv.get(name)
        if not rows:
            # The contest is re-run over the removed names alone, which is the same rule
            # over a subset; a name with no survivor here would mean the two runs of it
            # disagree, and that is a defect rather than a missing row.
            raise SystemExit(f"{name} was refused by the gate but the contest re-run over "
                             f"the refused names alone finds no survivor for it")
        win = max(rows, key=lambda r: r["bits"])
        out[name] = {"winning_subject": win["subject"], "bits": win["bits"],
                     "pident": win.get("pident"),
                     "families_that_fired": mobile_by_subject.get(win["subject"], []),
                     "other_surviving_rows": len(rows) - 1}
    return out


# --------------------------------------------------------------------------- the report

#: The committed plasmid-arm numbers of results/mobile_gene_gate/, read from the committed
#: file rather than typed, because a number typed into a report is a number without
#: provenance and this repo has had to withdraw claims whose prose drifted from its outputs.
PLASMID_RESULT = Path("results/mobile_gene_gate/mobile_gene_gate_plasmid_s1.json")

#: The already-shipped subject witness's measured exchange rate, in points of plasmid
#: false-call rate per 1% of real phage calls lost (results/plasmid_ambiguity/ 6).
WITNESS_EXCHANGE_RATE = 1.79


def subsets(members: dict) -> dict[str, dict[str, list[str]]]:
    """The declared sub-populations, as name lists, for each unit.

    Every one is a rule over a committed field of experiments/distant_panel.json. The
    headline is `phage_named`; the molecule-word arms are reported beside it and NOT instead
    of it, because that word is the GenBank LOCUS word and 4 of 160 are wrong.
    """
    gens = members["panel_genomes"]
    kind = members["kind"]
    phage = set(members["phage_named"])
    groups = {
        "phage_named": [g for g in gens if g in phage],
        "phage_named_DNA_word": [g for g in gens if g in phage and kind[g] == "DNA"],
        "DNA_word": [g for g in gens if kind[g] == "DNA"],
        "RNA_word": [g for g in gens if kind[g] == "RNA"],
        "all_160": list(gens),
    }
    out = {}
    for label, accs in groups.items():
        out[label] = {
            "panel_genomes": list(accs),
            "panel_fragments": [n for a in accs for n in members["fragments_of"][a]],
        }
    return out


def genomes_of(names: list[str]) -> set[str]:
    """`NC_009514.1|frag0007` -> `NC_009514.1`; a genome name is its own parent.

    A fragment count without the number of distinct genomes behind it is unreadable: one
    divergent genome whose whole length is refused reads as a large fragment cost and a cost
    of one genome, and those are different findings.
    """
    return {n.split("|")[0] for n in names}


def refusing_families(detail: dict, groups: dict, unit: str) -> dict:
    """family -> how many refusals it fired on, overall and on the phage arm.

    A SUBJECT CAN CARRY SEVERAL FAMILIES, so these counts sum ABOVE the number of
    refusals and are not a partition. Said here because a census that looks like a
    partition and is not is how a reader ends up adding 23 refusals out of 13.
    """
    phage = set(groups["phage_named"][unit])
    overall: dict[str, int] = collections.Counter()
    on_phage: dict[str, int] = collections.Counter()
    for name, d in detail.items():
        for fam in d["families_that_fired"]:
            overall[fam] += 1
            if name in phage:
                on_phage[fam] += 1
    return {"not_a_partition": "a subject can carry several families, so these counts sum "
                               "above the number of refusals",
            "refusals_by_family": dict(sorted(overall.items(), key=lambda kv: -kv[1])),
            "refusals_by_family_on_the_phage_arm": dict(
                sorted(on_phage.items(), key=lambda kv: -kv[1]))}


def detection_loss(kept: set[str], removed: set[str], groups: dict) -> dict:
    """Genomes whose EVERY fragment call the gate refuses - the only cost that is a miss.

    AMENDMENT 1 (2026-12-06, after the first pass and before any verdict was written). A
    percentage of fragment calls is the unit results/mobile_gene_gate/ measured in and it is
    kept as the headline, but it cannot say whether a genome STOPPED BEING FOUND: a phage
    with ten called fragments that loses one is still reported, and a phage with one called
    fragment that loses it is not. For a tool that reports contigs that difference is the
    whole sensitivity question, so this unit is added. It is declared post hoc, which is
    recorded here and in the declaration's amendments rather than presented as foreseen.
    """
    out = {}
    for label, sets_ in groups.items():
        names = set(sets_["panel_fragments"])
        per: dict[str, list[int]] = {}
        for n in kept & names:
            per.setdefault(n.split("|")[0], [0, 0])[0] += 1
        for n in removed & names:
            per.setdefault(n.split("|")[0], [0, 0])[1] += 1
        lost = sorted(g for g, (c, r) in per.items() if r > 0 and c == r)
        out[label] = {"genomes_with_at_least_one_fragment_call": len(per),
                      "genomes_whose_every_fragment_call_is_refused": len(lost),
                      "the_genomes": lost}
    return out


def cmd_report(args: argparse.Namespace) -> None:
    members = json.loads((args.panel / "members.json").read_text())
    gate = json.loads((args.gate / "gate.json").read_text())
    groups = subsets(members)
    plasmid = json.loads(PLASMID_RESULT.read_text())["arms"]["neg_plasmid_b1500"]
    plasmid_calls_n = plasmid["shipped_route"]
    plasmid_removed_n = plasmid["arms"][PRODUCTION_ARM]["n_removed"]
    plasmid_benefit_points = round(100.0 * plasmid_removed_n / plasmid["asked"], 2)

    out: dict = {
        "what_this_is": "the cost of the declared production gate on REAL published "
                        "prokaryotic-virus calls, per identity tier, with the relatives "
                        "removed. The benefit side is the committed plasmid arm and is not "
                        "re-measured here; no specificity number at any tier is claimed.",
        "the_production_arm": PRODUCTION_ARM,
        "the_plasmid_arm_it_is_weighed_against": {
            "source": str(PLASMID_RESULT),
            "fragments_asked": plasmid["asked"],
            "shipped_route_calls": plasmid_calls_n,
            "gate_removes": plasmid_removed_n,
            "false_call_points_removed": plasmid_benefit_points,
        },
        "index_proteins_removed": gate["index_proteins_removed"],
        "tiers": {},
        "nulls": {},
        "controls": {},
    }

    for tier in TIERS:
        per_arm = gate["tiers"][tier]
        row: dict = {"realised_identity": {}, "units": {}}
        ident = gate["axis"][tier]
        for label, sets_ in groups.items():
            vals = [ident[a]["identity"] for a in sets_["panel_genomes"]
                    if ident.get(a, {}).get("identity") is not None]
            none_left = [a for a in sets_["panel_genomes"]
                         if ident.get(a, {}).get("identity") is None]
            vals_sorted = sorted(vals)
            row["realised_identity"][label] = {
                "genomes": len(sets_["panel_genomes"]),
                "with_a_surviving_relative": len(vals),
                "no_measurable_relative": len(none_left),
                "median": (round(vals_sorted[len(vals_sorted) // 2], 2)
                           if vals_sorted else None),
                "min": round(min(vals), 2) if vals else None,
                "max": round(max(vals), 2) if vals else None,
            }
        for unit in ("panel_genomes", "panel_fragments"):
            arm = per_arm[unit]
            kept = set(arm["the_calls_the_shipped_route_reports"])
            removed = set(arm["arms"][PRODUCTION_ARM]["removed"])
            cells = {}
            for label, sets_ in groups.items():
                names = set(sets_[unit])
                k = kept & names
                r = removed & names
                cells[label] = {
                    "asked": len(names),
                    "shipped_route_calls": len(k),
                    "gate_removes": len(r),
                    "percent_of_calls_removed": (round(100.0 * len(r) / len(k), 3)
                                                 if k else None),
                    "distinct_genomes_called": len(genomes_of(sorted(k))),
                    "distinct_genomes_with_a_removal": len(genomes_of(sorted(r))),
                    "the_removals": sorted(r),
                }
                # THE EXCHANGE RATE, in the repo's own unit, and None where the cost is
                # zero: a rate with a zero denominator is not an infinite rate, it is a
                # cost this population could not measure, and printing inf would read as
                # the gate being free rather than as the arm being too small to charge it.
                pct = cells[label]["percent_of_calls_removed"]
                cells[label]["exchange_rate_points_per_percent_lost"] = (
                    round(plasmid_benefit_points / pct, 2) if pct else None)
                cells[label]["beats_the_shipped_witness"] = (
                    None if not pct
                    else plasmid_benefit_points / pct > WITNESS_EXCHANGE_RATE)
            detail = arm.get("the_removals_in_detail", {})
            row["units"][unit] = {
                "whole_arm": {k: arm[k] for k in ("asked", "protein_tier",
                                                  "contest_survivors", "shipped_route")},
                "C2_subjects_carrying_a_mobile_family":
                    arm["C2_subjects_carrying_a_mobile_family"],
                "C1_subjects_carrying_a_virion_family":
                    arm["C1_subjects_carrying_a_virion_family"],
                "F7_overlap_with_the_witness": arm["F7_overlap_with_the_witness"],
                "by_population": cells,
                "the_refusing_families": refusing_families(detail, groups, unit),
            }
            if unit == "panel_fragments":
                row["units"][unit]["detection_loss"] = detection_loss(
                    kept, removed, groups)
        out["tiers"][tier] = row

    # THE NULLS. Reported as an explicit census per tier, because an empty table and a
    # search that never ran look identical.
    for tier in TIERS:
        out["nulls"][tier] = {
            f"shuffled_s{s}": {
                "asked": gate["tiers"][tier][f"shuffled_s{s}"]["asked"],
                "protein_tier": gate["tiers"][tier][f"shuffled_s{s}"]["protein_tier"],
                "shipped_route_calls": gate["tiers"][tier][f"shuffled_s{s}"]["shipped_route"],
                "gate_removes":
                    gate["tiers"][tier][f"shuffled_s{s}"]["arms"][PRODUCTION_ARM]["n_removed"],
            } for s in range(1, args.null_seeds + 1)}

    # K2's control: the FIXED random gate, pooled across the plasmid arm and this one.
    # The broken first version drew n calls from one arm and counted n. This is the version
    # results/mobile_gene_gate/ fixed it to, imported.
    import random as _random
    out["controls"]["C6_random_gate_across_the_arms"] = {}
    for tier in ("id35", "id25"):
        for unit in ("panel_genomes", "panel_fragments"):
            cell = out["tiers"][tier]["units"][unit]["by_population"]["phage_named"]
            rng = _random.Random(args.seed)
            out["controls"]["C6_random_gate_across_the_arms"][f"{tier}:{unit}"] = \
                mgg.random_gate(plasmid_calls_n, cell["shipped_route_calls"],
                                plasmid_removed_n, cell["gate_removes"], rng, args.draws)

    out["controls"]["C7_the_mirror_is_C1_restated"] = {
        tier: {unit: gate["tiers"][tier][unit]["C7_the_mirror"]["n_removed"]
               for unit in ("panel_genomes", "panel_fragments")} for tier in TIERS}
    out["controls"]["F3_removal_by_identity_of_the_winning_hsp"] = {
        tier: {unit: {b: {"calls": v["calls"],
                          "removed": v["removed"][PRODUCTION_ARM]}
                      for b, v in gate["tiers"][tier][unit]
                      ["F3_removal_by_identity_of_the_winning_hsp"].items()}
               for unit in ("panel_genomes", "panel_fragments")} for tier in TIERS}

    # THE KILL CONDITIONS, evaluated against the thresholds the declaration fixed before
    # the run. Computed here rather than read off the prose, so the verdict cannot drift.
    kill = declared()["the_kill_conditions"]
    k1_threshold = 1.69
    k1 = {}
    for tier in ("id35", "id25"):
        cell = out["tiers"][tier]["units"]["panel_fragments"]["by_population"]["phage_named"]
        pct = cell["percent_of_calls_removed"]
        k1[tier] = {"percent_of_phage_fragment_calls_removed": pct,
                    "threshold": k1_threshold,
                    "fires": bool(pct is not None and pct >= k1_threshold)}
    could_fire = {tier: out["tiers"][tier]["units"]["panel_fragments"]
                  ["C2_subjects_carrying_a_mobile_family"]["mobile_strict"]
                  for tier in TIERS}
    # K2 reads the fixed random gate: the measured cost must sit far BELOW the draws.
    k2 = {}
    for key, c6 in out["controls"]["C6_random_gate_across_the_arms"].items():
        k2[key] = {"removed_on_the_positive_arm": c6["removed_positive"],
                   "expected_at_random": c6["expected_on_the_positive_arm"],
                   "draws_at_or_below_the_measured_cost":
                       c6["draws_at_or_below_the_measured_cost"],
                   "draws": c6["draws"],
                   "fires": c6["draws_at_or_below_the_measured_cost"] > 0.05 * c6["draws"]}
    k4 = {"committed_cascade": str(Path("results/distant_range/cascade.json")),
          "per_tier": args.baseline_check,
          "verify_filter_equals_rebuild": args.verify_agrees,
          "fires": (not args.verify_agrees) or args.baseline_fires}
    out["the_kill_conditions"] = {
        "K1_ship_blocking": {"statement": kill["K1_ship_blocking"], "per_tier": k1,
                             "fires": any(v["fires"] for v in k1.values())},
        "K2_no_content_at_distance": {"statement": kill["K2_no_content_at_distance"],
                                      "per_arm": k2,
                                      "fires": any(v["fires"] for v in k2.values())},
        "K4_staging": {"statement": kill["K4_staging"], **k4},
        "K3_could_not_fail": {
            "statement": kill["K3_could_not_fail"],
            "calls_whose_winning_subject_carries_a_mobile_family": could_fire,
            "fires": all(v == 0 for v in could_fire.values())},
        "K5_the_instrument_moved": {
            "statement": kill["K5_the_instrument_moved"],
            "pfam_sha256_matches_the_committed_release": args.pfam_sha256_matches,
            "fires": not args.pfam_sha256_matches},
    }

    args.out.mkdir(parents=True, exist_ok=True)
    man = {"script": "experiments/mobile_gate_distant.py report", "seed": args.seed,
           "declaration_sha256": pe.sha256(DECL),
           "panel_sha256": pe.sha256(dr.PANEL),
           **provenance.provenance(Path(__file__))}
    (args.out / "report.json").write_text(json.dumps(out, indent=1) + "\n")
    (args.out / "report_manifest.json").write_text(json.dumps(man, indent=1) + "\n")
    print(json.dumps({"K1": out["the_kill_conditions"]["K1_ship_blocking"]["per_tier"],
                      "could_fire": could_fire}, indent=1))


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    sub = ap.add_subparsers(dest="cmd", required=True)

    p = sub.add_parser("panel", help="fetch the committed panel and lay out the arms")
    p.add_argument("--gbff", type=Path, default=None,
                   help="the release gbff; accessions it lacks come from NCBI efetch")
    p.add_argument("--out", type=Path, required=True)
    p.add_argument("--null-seeds", type=int, default=5)
    p.add_argument("--seed", type=int, default=1)
    p.set_defaults(fn=cmd_panel)

    g = sub.add_parser("gate", help="the gate grid per tier per arm")
    g.add_argument("--panel", type=Path, required=True, help="the panel step's output dir")
    g.add_argument("--panel-hits", type=Path, required=True, help="blastp of panel CDS")
    g.add_argument("--genome-hits", type=Path, required=True,
                   help="blastx of the whole genomes; the tier removal is the UNION of "
                        "what this route and the blastp route reach")
    g.add_argument("--viral-hits", action="append", required=True, metavar="ARM=PATH")
    g.add_argument("--cellular-hits", action="append", required=True, metavar="ARM=PATH")
    g.add_argument("--subject-cellular", type=Path, required=True)
    g.add_argument("--hmm-dir", type=Path, required=True)
    g.add_argument("--scans", type=Path, required=True)
    g.add_argument("--null-seeds", type=int, default=5)
    g.add_argument("--operating-bitscore", type=float, default=dr.OPERATING_BITSCORE)
    g.add_argument("--out", type=Path, required=True)
    g.add_argument("--seed", type=int, default=1)
    g.set_defaults(fn=cmd_gate)

    r = sub.add_parser("report", help="the populations, the exchange rates, the kills")
    r.add_argument("--panel", type=Path, required=True)
    r.add_argument("--gate", type=Path, required=True)
    r.add_argument("--null-seeds", type=int, default=5)
    r.add_argument("--draws", type=int, default=200)
    r.add_argument("--pfam-sha256-matches", action="store_true",
                   help="assert K5: the Pfam release behind the profile libraries is the "
                        "one results/mobile_gene_gate/ hashed. Passed by the run script "
                        "after it compares the hashes, never defaulted true.")
    r.add_argument("--verify-agrees", action="store_true",
                   help="assert K4's second half: distant_range.py verify agreed at id25. "
                        "Passed by the run script after reading verify_id25.json.")
    r.add_argument("--baseline-check", type=str, default=None,
                   help="K4's first half, as the run script computed it against the "
                        "committed results/distant_range/cascade.json")
    r.add_argument("--baseline-fires", action="store_true")
    r.add_argument("--out", type=Path, required=True)
    r.add_argument("--seed", type=int, default=1)
    r.set_defaults(fn=cmd_report)

    args = ap.parse_args()
    args.fn(args)


if __name__ == "__main__":
    main()
