"""Is family placement a distance instrument? Calibrate it against known divergence.

WHY THIS EXISTS. `results/family_sort/` places genes in Pfam families and reports
`family_bits_per_pos` beside them with the disclaimer that it is not a distance. That
leaves the product's second half missing: Imo's combined signal is **"new AND like X"**,
and 92.0% of that run's placements carry no named relative, so the only graded column
available for the "how far" half is one nobody has calibrated against anything. This
measures it where the answer is known in advance.

THE DESIGN, AND THE ONE CONTROL THAT DECIDES IT. A panel of pinned viral reference genomes
is walked away from itself by uniform substitution at 0/5/10/20/30% (`spike_holdout.mutate`,
imported -- the repo's own ladder, and the same rungs as `results/profile_reach/` and
`results/nucleotide_ladder/`), five seeds per rung. Every walked genome's ORFs are scored
against the full Pfam atlas, and the placement share is read TWICE:

  * **all families** -- which is the quantity `family_sort` reports, and which at these
    distances is mostly the query's own family recognising a mutated copy of itself. That
    is database proximity, and SPEC 1.1 is explicit that a search cannot answer "is this
    new" because score ordering tracks it.
  * **own families held out** -- the families the UNMUTATED genome places in are removed
    from scoring, so what is left is placement by a family the query is not a member of.
    This is the arm that separates distance from proximity, and if it does not order the
    rungs then the graded column is not a distance and this is written up as a negative.

HOLDING OUT AT SCORING TIME RATHER THAN BUILDING A SECOND ATLAS IS EXACT AT THE REPORTED
OPERATING POINT, AND ONLY THERE. Pfam's gathering cutoffs are per-family curated bit
thresholds and do not depend on the size of the model set, which this repo measured
directly: `results/profile_reach/` found GA identical across two passes while per-domain
E-values moved by up to 0.42 points when the target set grew. So dropping a family's hits
after the search gives the same calls as searching an atlas without it. At the E-value point
it does not, because an E-value depends on the set it was computed against; the E-value
figures here are therefore reported as the full-atlas ones and are NOT a held-out arm.

THE X-AXIS IS STATED IN BOTH UNITS, BECAUSE THE RUNG IS NOT THE DISTANCE. Uniform
nucleotide substitution with no selection and no codon structure diverges protein sequence
far faster than real evolution does, so a 30% rung is not a 30%-divergent relative. The
realised protein identity is therefore measured for each rung -- reference protein against
the mutated genome's translation of the SAME coordinates, which needs no aligner because
the walk has no indels -- and every curve is reported against that as well as against the
rung. A placement share plotted against a substitution rate alone would be unreadable.

ORF CALLING IS INSIDE THE LADDER, AND THAT IS DELIBERATE. Divergence destroys start codons
and introduces stops, so the number of ORFs called falls with the rung. A placement share
over *called* ORFs would hide that: an arm whose genes have vanished looks like an arm whose
genes went unrecognised. Both denominators are reported -- share of called ORFs, and share
of the unmutated genome's ORF count.

THE NULL. Dinucleotide-shuffled genomes through the identical path
(`shuffle_control.shuffle_arm`, imported, never reimplemented). It says what this path reads
on sequence carrying no information, and it is not a bias statement: the bias on real input
here is that a mutated copy of a genome keeps being recognised by its own family, which is
what the held-out arm removes rather than what the shuffle removes.

WHAT IT CANNOT SAY. Nothing about indels or rearrangement. Nothing about whether a family's
own gathering cutoff is well placed for a remote member -- that is the curators' call and
this measures its consequence, not its correctness. And nothing that licenses ranking
contigs by novelty: the deliverable here is **distance to the nearest family we hold**, it
ships with the family's name or not at all, and the archived kill of novelty-by-search
(SPEC 11.1) applies to any reading of it as newness.

`experiments/family_sort.py`'s `profiles` is IMPORTED, not re-typed: the two operating
points, the per-family grading and the bits-per-position ranking are its instrument, and a
second copy of them would be a second instrument reading one quantity. Its content hash is
in the manifest. That makes this script depend on PR #67 being in the tree, which the
preflight says rather than discovers.

Usage:
  python3 -I experiments/divergence_calibration.py --seed 1 \\
      --pfam data/db/pfam/Pfam-A.hmm --genomes data/calibration \\
      --threads 4 --work work/divergence_calibration \\
      --out results/divergence_calibration --tag s1
"""
from __future__ import annotations

import argparse
import collections
import hashlib
import json
import random
import statistics as st
import sys
import time
import urllib.request
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))

import loud
import provenance
from divergent_contig_workup import call_orfs
from shuffle_control import shuffle_arm
from spike_holdout import mutate

ROOT = Path(__file__).resolve().parents[1]

#: The panel, pinned by accession. Chosen to span families rather than to be large: each
#: genome contributes its own family set, and the held-out arm is only meaningful per
#: genome, so thirteen family sets is the unit that matters and not the base count.
#: D00239 is first because it is this repo's one clean holdout (`results/spike_holdout/`,
#: `results/profile_reach/`), so the ladder here starts from the genome the read-level
#: ladder was measured on. NC_001890 and NC_001330 are Fiersviridae, the family this
#: sample's own divergent contigs belong to (`results/divergent_contigs/`), so the panel
#: is not all human pathogens pointed away from the material. Big dsDNA genomes
#: (herpesviruses, 150-240 kb) are left out on cost, which is a stated bound.
PANEL = {
    "D00239": "human rhinovirus A1B (Picornaviridae) - this repo's clean holdout",
    "NC_045512": "SARS-CoV-2 (Coronaviridae)",
    "NC_001959": "Norovirus GI (Caliciviridae)",
    "NC_001477": "Dengue virus 1 (Flaviviridae)",
    "NC_004102": "Hepatitis C virus (Flaviviridae)",
    "NC_001802": "HIV-1 (Retroviridae)",
    "NC_002549": "Zaire ebolavirus (Filoviridae)",
    "NC_001547": "Sindbis virus (Togaviridae)",
    "NC_003977": "Hepatitis B virus (Hepadnaviridae)",
    "NC_001416": "Escherichia phage lambda (dsDNA, Siphoviridae)",
    "NC_001422": "Escherichia phage phiX174 (ssDNA, Microviridae)",
    "NC_001890": "Escherichia virus Qbeta (ssRNA, Fiersviridae)",
    "NC_001330": "Escherichia virus MS2 (ssRNA, Fiersviridae)",
}

EFETCH = ("https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi"
          "?db=nuccore&id={acc}&rettype=fasta&retmode=text")

#: The standard genetic code, for translating a FIXED span of the mutated genome against
#: the reference protein for the same span. Not an ORF caller and not a replacement for
#: one: `call_orfs` (pyrodigal, meta mode) remains the only thing that decides what a gene
#: is. This exists so that realised protein identity can be measured on identical
#: coordinates, which is what makes the rung readable as a distance.
CODONS = {}
for _i, _aa in enumerate(
        "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"):
    _b = "TCAG"
    CODONS[_b[_i // 16] + _b[(_i // 4) % 4] + _b[_i % 4]] = _aa


def translate(nt: str) -> str:
    return "".join(CODONS.get(nt[i:i + 3].upper(), "X")
                   for i in range(0, len(nt) - len(nt) % 3, 3))


def revcomp(s: str) -> str:
    return s.translate(str.maketrans("ACGTacgt", "TGCAtgca"))[::-1]


def span_aa(genome: str, start: int, end: int, strand: int) -> str:
    """The translation of one fixed span, pyrodigal's 1-based inclusive coordinates."""
    nt = genome[start - 1:end]
    if strand < 0:
        nt = revcomp(nt)
    return translate(nt).rstrip("*")


def identity(a: str, b: str) -> float | None:
    """Per-position identity over the shared length. No aligner, because the walk has no
    indels, so the two strings are already in register."""
    n = min(len(a), len(b))
    if not n:
        return None
    return sum(1 for i in range(n) if a[i] == b[i]) / n


def _efetch(accs: list[str], tries: int = 6) -> dict[str, str]:
    """One request for every accession still missing, with backoff.

    ONE request rather than one per genome: NCBI allows three a second without a key, and
    the egress proxy answers 429 on its own when too many connections are open at once, so
    a loop of thirteen requests fails for a reason that has nothing to do with the panel.
    Backoff rather than a bare retry because a 429 answered immediately is answered again.
    """
    url = EFETCH.format(acc=",".join(accs))
    last = None
    for attempt in range(tries):
        try:
            with urllib.request.urlopen(url, timeout=300) as r:
                text = r.read().decode()
            break
        except Exception as e:  # noqa: BLE001 - re-raised below if every try fails
            last = e
            time.sleep(5 * (attempt + 1))
    else:
        raise SystemExit(f"efetch failed for {len(accs)} accessions: {last}")
    out, acc, buf = {}, None, []
    for line in text.splitlines():
        if line.startswith(">"):
            if acc:
                out[acc] = "\n".join(buf)
            acc = line[1:].split()[0].split(".")[0]
            buf = [line]
        else:
            buf.append(line)
    if acc:
        out[acc] = "\n".join(buf)
    missing = [a for a in accs if a not in out]
    if missing:
        raise SystemExit(f"efetch returned nothing for {missing}: a genome silently "
                         f"absent from the panel would shrink the ladder without saying so")
    return out


def fetch_panel(dest: Path) -> dict[str, dict]:
    """One FASTA per accession, cached, with a content hash recorded per genome."""
    dest.mkdir(parents=True, exist_ok=True)
    need = [a for a in PANEL
            if not (dest / f"{a}.fa").exists() or (dest / f"{a}.fa").stat().st_size == 0]
    if need:
        for acc, text in _efetch(need).items():
            (dest / f"{acc}.fa").write_text(text + "\n")
    out = {}
    for acc, what in PANEL.items():
        f = dest / f"{acc}.fa"
        text = f.read_text()
        seq = "".join(l.strip() for l in text.splitlines() if not l.startswith(">"))
        if len(seq) < 1000:
            raise SystemExit(f"{acc}: {len(seq)} nt read from {f}. A short read here is a "
                             f"truncated download, which would be scored as a genome")
        out[acc] = {"what": what, "seq": seq.upper(), "nt": len(seq),
                    "sha256_16": hashlib.sha256(text.encode()).hexdigest()[:16]}
    return out


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--seed", type=int, default=1)
    ap.add_argument("--pfam", type=Path, required=True)
    ap.add_argument("--genomes", type=Path, default=ROOT / "data/calibration")
    ap.add_argument("--divergence", type=float, nargs="+",
                    default=[0.0, 0.05, 0.10, 0.20, 0.30],
                    help="the repo's own ladder; see results/nucleotide_ladder/")
    ap.add_argument("--seeds", type=int, default=5,
                    help="walks per rung. A single-seed conclusion from simulated data is "
                         "noise (CLAUDE.md); the 0% rung is deterministic and is run once")
    ap.add_argument("--min-aa", type=int, default=60)
    ap.add_argument("--profile-evalue", type=float, default=1e-3)
    ap.add_argument("--max-families", type=int, default=5)
    ap.add_argument("--threads", type=int, default=4)
    ap.add_argument("--work", type=Path, default=ROOT / "work/divergence_calibration")
    ap.add_argument("--out", type=Path, default=ROOT / "results/divergence_calibration")
    ap.add_argument("--tag", default="s1")
    ap.add_argument("--preflight", action="store_true")
    args = ap.parse_args()

    family_sort = ROOT / "experiments/family_sort.py"
    pre = loud.Preflight("divergence_calibration.py")
    pre.file(args.pfam, "Pfam-A.hmm atlas")
    pre.file(family_sort, "experiments/family_sort.py (PR #67): its `profiles` is the "
                          "profile instrument here and is imported, not re-typed")
    pre.module("pyrodigal", "the ORF caller")
    pre.module("pyhmmer", "the profile search")
    pre.done(args.preflight)

    sys.path.insert(0, str(ROOT / "experiments"))
    from family_sort import profiles  # noqa: E402  (preflighted above)

    args.work.mkdir(parents=True, exist_ok=True)
    args.out.mkdir(parents=True, exist_ok=True)
    t_start = time.perf_counter()
    panel = fetch_panel(args.genomes)
    print(f"{len(panel)} genomes, {sum(g['nt'] for g in panel.values())} nt")

    # ---- build every arm's ORFs, named so one search pass can carry all of them
    queries: dict[str, str] = {}
    orf_rows: list[dict] = []
    reference_aa: dict[str, list[dict]] = {}
    counts: dict[tuple, int] = {}
    for acc, g in panel.items():
        ref_orfs = call_orfs({acc: g["seq"]}, args.min_aa)
        reference_aa[acc] = ref_orfs
        arms = [("real", 0.0, 0)]
        for d in args.divergence:
            if d == 0.0:
                continue
            arms += [("real", d, s) for s in range(1, args.seeds + 1)]
        arms += [("shuffled", 0.0, s) for s in range(1, args.seeds + 1)]
        for kind, d, s in arms:
            # Deterministic across processes. `hash()` on a str is salted per
            # interpreter unless PYTHONHASHSEED is set, so seeding a walk from it makes
            # the run unreproducible while looking seeded -- the same shape of defect as
            # a manifest naming an index that was not read.
            rng = random.Random(int(hashlib.sha256(
                f"{args.seed}|{acc}|{kind}|{d}|{s}".encode()).hexdigest()[:16], 16))
            if kind == "shuffled":
                seq = shuffle_arm({acc: g["seq"]}, rng, kind="dinuc")["shuffled"].get(acc)
                if seq is None:
                    raise SystemExit(f"{acc}: the dinucleotide walk returned the input. "
                                     f"shuffle_control raises for that; a genome dropped "
                                     f"here would deflate the null silently")
            else:
                seq = mutate(g["seq"], d, rng) if d else g["seq"]
            label = f"{acc}|{kind}|d{d:.2f}|s{s}"
            called = call_orfs({label: seq}, args.min_aa)
            counts[(acc, kind, d, s)] = len(called)
            for o in called:
                queries[o["orf"]] = o["aa"]
                orf_rows.append({**o, "accession": acc, "kind": kind,
                                 "divergence": d, "walk_seed": s})
            # Realised protein identity on the REFERENCE coordinates, so the x-axis is a
            # measured divergence and not the knob that was turned.
            if kind == "real" and d:
                ids = [i for o in ref_orfs
                       if (i := identity(o["aa"], span_aa(seq, o["start"], o["end"],
                                                          o["strand"]))) is not None]
                counts[("aa_identity", acc, d, s)] = st.median(ids) if ids else None

    print(f"{len(queries)} ORFs over {len(counts)} arms; one profile pass")
    prof = profiles(queries, args.pfam, args.threads, args.profile_evalue,
                    args.max_families)
    hits_ga, hits_ev = prof["hits"]["gathering"], prof["hits"]["evalue"]

    # ---- the query's own families: what the UNMUTATED genome places in
    # Read off the d=0 arm's own rows rather than reconstructed from the reference ORF
    # names: the two name sets are equal by construction, and relying on that is how a
    # join silently matches nothing and reports an empty set as "no own families".
    own: dict[str, set] = {a: set() for a in panel}
    zero = [r for r in orf_rows if r["kind"] == "real" and r["divergence"] == 0.0]
    if not zero:
        raise SystemExit("no 0% rung in the ladder: the own-family set is defined by it, "
                         "and without it the held-out arm would silently hold out nothing")
    for r in zero:
        for row in hits_ga.get(r["orf"], []):
            own[r["accession"]].add(row["family"])

    def cell(kind: str, d: float, s: int) -> dict:
        """One ladder cell, read at both the full atlas and with own families held out."""
        rows = [r for r in orf_rows
                if r["kind"] == kind and r["divergence"] == d and r["walk_seed"] == s]
        n_ref = sum(len(reference_aa[a]) for a in {r["accession"] for r in rows}) or None
        placed_all = placed_held = 0
        bits_all, bits_held = [], []
        for r in rows:
            ga = hits_ga.get(r["orf"], [])
            if ga:
                placed_all += 1
                bits_all.append(max(h["bits_per_pos"] for h in ga))
            foreign = [h for h in ga if h["family"] not in own[r["accession"]]]
            if foreign:
                placed_held += 1
                bits_held.append(max(h["bits_per_pos"] for h in foreign))
        return {
            "orfs_called": len(rows),
            "orfs_in_reference": n_ref,
            "orf_survival": (len(rows) / n_ref) if n_ref else None,
            "placed_all_families": placed_all,
            "share_of_called": (placed_all / len(rows)) if rows else None,
            "share_of_reference_orfs": (placed_all / n_ref) if n_ref else None,
            "placed_own_families_held_out": placed_held,
            "share_of_called_held_out": (placed_held / len(rows)) if rows else None,
            "share_of_reference_orfs_held_out": (placed_held / n_ref) if n_ref else None,
            "bits_per_pos_median": st.median(bits_all) if bits_all else None,
            "bits_per_pos_median_held_out": st.median(bits_held) if bits_held else None,
            "placed_at_evalue_full_atlas": sum(1 for r in rows if hits_ev.get(r["orf"])),
        }

    def spread(values: list) -> dict:
        """Observed min-max over seeds, never a standard deviation.

        Five seeds give an honest range and a useless variance: the sampling error of a
        five-sample standard deviation swamps the effect it would be measuring, and this
        repo has a measurement where it reverses the sign (`results/block_position_bias/`).
        """
        vs = [v for v in values if v is not None]
        if not vs:
            return {"n": 0, "median": None, "min": None, "max": None}
        return {"n": len(vs), "median": st.median(vs), "min": min(vs), "max": max(vs)}

    ladder = {}
    for d in args.divergence:
        seeds = [0] if d == 0.0 else list(range(1, args.seeds + 1))
        cells = [cell("real", d, s) for s in seeds]
        aa = [counts.get(("aa_identity", a, d, s)) for a in panel for s in seeds]
        ladder[f"{d:.2f}"] = {
            "rung_substitutions_per_site": d,
            "realised_protein_identity": spread([v for v in aa if v is not None]),
            "seeds": len(seeds),
            "share_of_called": spread([c["share_of_called"] for c in cells]),
            "share_of_called_held_out": spread(
                [c["share_of_called_held_out"] for c in cells]),
            "share_of_reference_orfs": spread(
                [c["share_of_reference_orfs"] for c in cells]),
            "share_of_reference_orfs_held_out": spread(
                [c["share_of_reference_orfs_held_out"] for c in cells]),
            "orf_survival": spread([c["orf_survival"] for c in cells]),
            "bits_per_pos_median": spread([c["bits_per_pos_median"] for c in cells]),
            "bits_per_pos_median_held_out": spread(
                [c["bits_per_pos_median_held_out"] for c in cells]),
            "cells": cells,
        }

    null_cells = [cell("shuffled", 0.0, s) for s in range(1, args.seeds + 1)]
    monotone_all = [ladder[f"{d:.2f}"]["share_of_called"]["median"]
                    for d in args.divergence]
    monotone_held = [ladder[f"{d:.2f}"]["share_of_called_held_out"]["median"]
                     for d in args.divergence]

    def orders(xs) -> bool:
        xs = [x for x in xs if x is not None]
        return all(a >= b for a, b in zip(xs, xs[1:])) and len(set(xs)) > 1

    result = {
        "question": ("does family placement, and the graded bits-per-position beside it, "
                     "order known divergence once the query's own family is held out"),
        "deliverable_if_it_does": ("distance to the nearest family we hold -- shipped with "
                                   "that family's name or not at all. Never novelty: "
                                   "SPEC 11.1 kills scoring novelty with a search, and "
                                   "this is a search"),
        "operating_points": {
            "reported": "gathering",
            "why": ("Pfam's curated per-family cutoffs do not depend on the size of the "
                    "model set, so holding a family out at scoring time gives the same "
                    "calls as an atlas without it. E-values do depend on it "
                    "(results/profile_reach/: up to 0.42 points when the target set grew), "
                    "so the E-value column here is full-atlas only and is NOT held out"),
            "profile_evalue": args.profile_evalue,
        },
        "panel": {a: {k: v for k, v in g.items() if k != "seq"} for a, g in panel.items()},
        "own_families": {a: sorted(f) for a, f in own.items()},
        "own_family_counts": {a: len(f) for a, f in own.items()},
        "ladder": ladder,
        "null_shuffled": {
            "cells": null_cells,
            "share_of_called": spread([c["share_of_called"] for c in null_cells]),
            "share_of_called_held_out": spread(
                [c["share_of_called_held_out"] for c in null_cells]),
            "orfs_called": spread([c["orfs_called"] for c in null_cells]),
            "what_it_says": ("what the whole path, ORF caller included, reads on sequence "
                             "carrying no information. It is not the bias arm: the bias on "
                             "real input is a genome's own family recognising a mutated "
                             "copy of itself, which the held-out arm removes"),
        },
        "verdict": {
            "all_families_orders_the_rungs": orders(monotone_all),
            "held_out_orders_the_rungs": orders(monotone_held),
            "medians_all": monotone_all,
            "medians_held_out": monotone_held,
            "reading": ("the full-atlas curve ordering the rungs is database proximity and "
                        "was never in doubt. Only the held-out curve is evidence that "
                        "placement carries distance to sequence the query is not a member "
                        "of; if it is flat, this is a negative and must be written up as "
                        "one"),
        },
        "models_searched": prof["models_searched"],
        "atlas": {"path": str(args.pfam), "bytes": args.pfam.stat().st_size},
        "orfs_scored": len(queries),
        "timings_seconds": {"profile": prof["seconds"],
                            "total": time.perf_counter() - t_start},
    }
    (args.out / f"divergence_calibration_{args.tag}.json").write_text(
        json.dumps(result, indent=2))

    with open(args.out / f"ladder_{args.tag}.tsv", "w") as h:
        cols = ["kind", "accession", "divergence", "walk_seed", "orf", "aa_len",
                "placed_at_gathering", "placed_held_out", "best_family",
                "best_family_bits_per_pos", "best_foreign_family",
                "best_foreign_bits_per_pos"]
        h.write("\t".join(cols) + "\n")
        for r in orf_rows:
            ga = hits_ga.get(r["orf"], [])
            foreign = [x for x in ga if x["family"] not in own[r["accession"]]]
            h.write("\t".join(str(x) for x in [
                r["kind"], r["accession"], f"{r['divergence']:.2f}", r["walk_seed"],
                r["orf"], r["aa_len"], bool(ga), bool(foreign),
                ga[0]["family"] if ga else "", ga[0]["bits_per_pos"] if ga else "",
                foreign[0]["family"] if foreign else "",
                foreign[0]["bits_per_pos"] if foreign else ""]) + "\n")

    (args.out / f"manifest_{args.tag}.json").write_text(json.dumps({
        "script": "experiments/divergence_calibration.py",
        **provenance.provenance(__file__),
        "invoked": {"experiments/family_sort.py":
                    hashlib.sha256(family_sort.read_bytes()).hexdigest()},
        "parameters": {k: (str(v) if isinstance(v, Path) else v)
                       for k, v in vars(args).items()},
        "wall_seconds": time.perf_counter() - t_start,
    }, indent=2))

    print(f"all families order the rungs: {orders(monotone_all)} {monotone_all}")
    print(f"own family held out: {orders(monotone_held)} {monotone_held}")


if __name__ == "__main__":
    main()
