"""Sort the contigs that could not be identified into resemblance families.

WHY THIS EXISTS. The cascade's second tier is the pile that assembled and could not be
named: 24,442 contigs of 45,180 on SRR34217566, reported until now as a count, a depth
and a distance to nothing. "Unidentified" is one word covering at least four different
findings, and a reader of their own water cannot act on any of them while they look the
same: a contig whose closest published protein is a named virus at 40% identity, a contig
with no relative at all but a curated domain family on it, a contig with neither that
nevertheless resembles six other contigs out of the same water, and a contig that
resembles nothing measured. This script separates those four and says which evidence put
each one where.

WHAT IT IS NOT. It is not a novelty score and it cannot become one. Both arms here are
searches, and SPEC §1.1 holds: a search answers *is this already known* and cannot answer
*is this new*, because score ordering tracks database proximity. Nothing in this output
ranks contigs by how new they are, and the family a contig lands in says only what it
RESEMBLES. The distance half of the answer is the identity column, which is reported
beside the family and never folded into it -- distance without a nearest-relative identity
is half an answer, and so is an identity without the distance it was measured over.

THE TWO ARMS, AND WHY BOTH. Measured in the sibling repository (`ramics/cognate`,
`notes/viral_families.md`, `notes/deep_families.md`) on this repository's own ORFs:

  1. PAIRWISE against published viral proteins reaches about **half** of them (0.500) and
     is accurate where it reaches (0.978 against an independently curated label, with
     every hit at or above 30% identity discarded, so that number is not a self-match).
     It also gives the thing a profile cannot: a NAME, and an identity to it.
  2. A PROFILE atlas placed **444 of the 532** ORFs pairwise missed at radius 30 (83.5%),
     at 0.994 agreement with the independently curated label. That is the entire case for
     running profiles here, and it is a case about COVERAGE AT DEPTH, not about accuracy:
     a profile scores a query against a family's position-specific variation rather than
     against one member of it, which is why it still reads something where pairwise is at
     background.

So the arms are a cascade and the output records which one fired, because an ORF placed by
a profile and an ORF placed by a named relative are two different claims. Both are run on
every ORF rather than the profile being run only on pairwise's misses: the overlap is the
only thing that says whether the two agree, and a cascade that never measures its own
second stage on the first stage's hits cannot report that.

WHAT ARRIVES AT THIS SCRIPT, AND THE BOUND IT PUTS ON EVERYTHING BELOW. Also measured in
cognate (`notes/hapax_handoff.md`): hapax's own divergent ORFs sit a median **61 identity
points** beyond the nearest published relative that any of those figures were measured on,
because that work had to use each ORF's nearest published relative as a stand-in -- this
repository commits no ORF sequences. So the numbers above are an UPPER BOUND on what this
script will do on real ORFs, and this script is the first place either repository runs the
cascade on the real query. Half of the ORFs hapax labels as carrying no Pfam domain have a
relative that does carry one, which says the family exists and the profile cannot reach
the ORF: the gap is distance, not a missing family, and building new families cannot close
it (cognate `notes/deep_families.md` §7).

THREE OPERATING POINTS, STATED BECAUSE A FRACTION WITHOUT ONE IS UNREADABLE (CLAUDE.md).
The profile arm is reported at BOTH Pfam's curated per-family gathering cutoff -- which is
what "this sequence is in this family" officially means -- and at a plain E-value floor.
They are not close together and the choice dominates the answer, which is the same shape
as one Kraken2 database removing 42.8%, 21.7% or 3.5% of the same library on its
confidence setting alone. Neither is used as a filter on the other: both are carried.

THE CONTROLS, AND WHY THERE ARE TWO KINDS (CLAUDE.md: a null is not a bias statement).

  * The SHUFFLED arm says what the whole path reads on sequence carrying no information.
    It is a dinucleotide-preserving shuffle of the CONTIGS, not of the proteins, so the
    ORF caller is inside the control: a null that starts from the real ORFs would never
    test the step that decides what a protein even is. The shuffle is
    `shuffle_control.dinuc_shuffle` through `shuffle_arm`, imported and never
    reimplemented, because the same naive copy shipped twice in two days and supplied 304
    of 304 of a null's significant hits.
  * The NON-VIRAL arm says what the path reads on REAL sequence for the wrong reason, which
    no shuffle can say. Pfam is overwhelmingly a cellular resource, so a bacterial ORF will
    legitimately carry families: the quantity this arm calibrates is therefore not "does
    it get a family" but "does it land in a family whose name carries a VIRAL role", which
    is the claim the page makes. The direction of the bias is up, and this arm is the
    control that removes it.

Both are run through the identical path and reported beside every census. A field that
reads the same on both is reported with that fact rather than hidden.

MUTUAL RESEMBLANCE, FOR WHAT NEITHER ARM PLACES. The remainder is grouped against itself:
ORFs that no reference reaches but that reach each other. This is the one measurement here
with no external reference, and it is the cheapest lever there is -- 1.4 MB of this
sample's own contigs removed more of its library than 272 MB of SILVA. It is still a
search, so it still cannot score novelty; it says these N contigs are the same unknown
thing, which is a statement about the sample and not about the databases. Two guards:
single-linkage components collapse into one blob at a loose threshold, so the largest
component's share is reported beside the count and a collapse is a finding rather than a
result; and the same grouping is run on the shuffled arm, because a grouping that also
groups noise has grouped length and composition.

WHAT IT REFUSES. It refuses to run without a pairwise reference or without an atlas, and
says which is missing: an arm that silently did not run and an arm that found nothing look
identical in an output, and that cost a withdrawn claim here before. It records "no
significant hits" as an explicit census over the ORFs ASKED, never over the ORFs that
answered -- a call table built by grouping the score frame has its silent queries missing
from every denominator, which read a false-call rate at 0.707 instead of 0.097 on exactly
this material. It does not use the learned function similarity, which is a measured
negative in both repositories: it reads zero on real hapax ORFs and equals its own
permuted control. It does not use short reads: profile reach at read level is a measured
negative and a positive only on contigs, where an ORF runs to hundreds of residues.

Usage:
  python3 -I experiments/family_sort.py \
      --contigs results/prod_SRR34217566/sample_contigs.fa.gz \
      --names results/prod_SRR34217566/run_s1/contigs.jsonl \
      --pfam data/db/pfam/Pfam-A.hmm \
      --viral-proteins data/db/prot/viral.1.protein.faa.gz \
      --nonviral tests/fixtures/genomes/background_ecoli.fa \
      --seed 1 --work work/family_sort --out family_sort_s1.json \
      --table family_calls_s1.tsv
"""
from __future__ import annotations

import argparse
import collections
import csv
import gzip
import hashlib
import json
import random
import sys
import time
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))  # python3 -I drops the script dir
import provenance
import shuffle_control
from conserved_positions import role_of
from divergent_contig_workup import call_orfs, gene_role

ROOT = Path(__file__).resolve().parents[1]

#: Roles whose NAME carries a viral claim. The non-viral arm is calibrated against this
#: set and not against "got any family at all", because Pfam is a cellular resource and a
#: bacterial ORF carrying a helicase domain is a correct call, not a false one. The split
#: is by what the page would SAY: `coat`, `maturation` and `lysis` are claims about a
#: virus particle, while `polymerase`, `helicase` and `protease` name enzymes that every
#: domain of life has. Kept narrow on purpose: a wide set would make the control easy to
#: pass by naming fewer things viral.
VIRAL_ROLES = ("coat", "capsid", "maturation", "lysis", "movement")

#: The alignment length below which an identity is a ratio of small whole numbers. The
#: same floor `divergent_contig_workup.MIN_ALN_AA` uses, so the two tiers agree about what
#: counts as a hit worth reporting an identity for.
MIN_ALN_AA = 30


class FamilySortError(RuntimeError):
    """Raised rather than running an arm that would be reported as having found nothing."""


# --------------------------------------------------------------------------- reading in


def read_fasta_with_titles(path: Path) -> dict[str, dict]:
    """FASTA to `{id: {"seq":..., "title":...}}`, reading gzip.

    Not `divergent_contig_workup.read_fasta`, for two reasons rather than taste: that one
    cannot read a gzip member, and the reference sets here ship gzipped; and it drops the
    rest of the defline, which is the only place the published TITLE of a subject lives.
    The title is what the role vocabulary reads, so dropping it would leave the pairwise
    arm with an accession and no function.
    """
    path = Path(path)
    opener = gzip.open if path.suffix == ".gz" else open
    out: dict[str, dict] = {}
    key, title, buf = None, "", []
    with opener(path, "rt") as fh:
        for line in fh:
            if line.startswith(">"):
                if key:
                    out[key] = {"seq": "".join(buf), "title": title}
                head = line[1:].strip()
                parts = head.split(None, 1)
                key, title, buf = parts[0], (parts[1] if len(parts) > 1 else ""), []
            elif line.strip():
                buf.append(line.strip())
    if key:
        out[key] = {"seq": "".join(buf), "title": title}
    return out


def sha16(path: Path) -> str:
    h = hashlib.sha256()
    with Path(path).open("rb") as fh:
        for block in iter(lambda: fh.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()[:16]


def wanted_names(names: Path | None) -> set[str] | None:
    """The contig names to keep, from a run's `contigs.jsonl`, or None for all of them.

    The stage is given the unidentified pile as a FASTA by `hapax run`. Running it from
    the repository instead means selecting that pile out of the committed whole assembly,
    and the committed `contigs.jsonl` is the list: it is the `contigs` stage's own output
    and names exactly the contigs that assembled and could not be identified. Selecting
    by name rather than re-running the classifier is deliberate -- a second identification
    pass would be a second instrument answering the same question by the same name, and
    the pile would no longer be the one the committed cascade numbers describe.
    """
    if names is None:
        return None
    keep = set()
    for line in Path(names).read_text().splitlines():
        if not line.strip():
            continue
        row = json.loads(line)
        if "contig" not in row:
            raise FamilySortError(
                f"{names} has a row with no `contig` key, so it is not a contigs.jsonl "
                f"this script can select on: {line[:120]}")
        keep.add(row["contig"])
    if not keep:
        raise FamilySortError(f"{names} names no contigs; refusing to run on an empty "
                             f"pile, which would report as 'nothing is placeable'")
    return keep


# ------------------------------------------------------------------------------- arm one


def pairwise(queries: dict[str, str], reference: dict[str, dict], threads: int,
             evalue: float) -> dict:
    """Best published relative per ORF, by phmmer, with the identity it was read at.

    ONE ENGINE, AND WHY IT IS NOT DIAMOND. The protein tier of the cascade and the
    per-gene workup both search with DIAMOND, and both answer a different question: is
    this contig the reference organism, and which gene carries the divergence. This stage
    asks which family an ORF belongs to, the profile arm is pyhmmer by necessity, and
    running the pairwise arm on a second engine would mean two instruments whose
    disagreement could not be read -- when two instruments disagree about a control, that
    has to be chased before any result, and here there would be no way to tell an engine
    difference from a finding. So both arms are the one pinned engine and the manifest
    says so.

    TWO IDENTITIES, BECAUSE A LOCAL IDENTITY IS NOT A DISTANCE. Smith-Waterman and
    phmmer alike return the best-scoring span, so two proteins sharing one conserved motif
    align over that motif and come back at 100%. `pident_aligned` is identity over the
    aligned columns and `pident_over_query` is the same matches over the whole query
    length; the second is the one that behaves like a distance and the first is the one
    every search reports. Both are carried and named, because a single identity column
    here has already been read as a distance in this repository.
    """
    import pyhmmer

    alpha = pyhmmer.easel.Alphabet.amino()
    block = pyhmmer.easel.DigitalSequenceBlock(alpha)
    for name, rec in reference.items():
        seq = rec["seq"].upper().replace("*", "").replace("-", "")
        if not seq:
            continue
        block.append(pyhmmer.easel.TextSequence(name=name.encode(),
                                                sequence=seq).digitize(alpha))
    qs = [pyhmmer.easel.TextSequence(name=k.encode(), sequence=v).digitize(alpha)
          for k, v in queries.items()]
    best: dict[str, dict] = {}
    t0 = time.time()
    if qs and len(block):
        for hits in pyhmmer.phmmer(qs, block, cpus=threads, E=evalue):
            qname = _txt(hits.query.name)
            # THE HIGHEST-SCORING INCLUDED HIT, FOUND BY LOOKING, not the first row in the
            # list. hmmer does sort its hits, so taking the first would normally be the
            # same answer -- but "normally" is how a tie broken by array order came to
            # inflate a control in the sibling repository, and one pass over the included
            # hits costs nothing next to the search that produced them.
            top = None
            for h in hits:
                if h.included and (top is None or float(h.score) > float(top.score)):
                    top = h
            if top is None:
                continue
            al = top.best_domain.alignment
            tgt, hmm = al.target_sequence, al.hmm_sequence
            matches = sum(1 for a, b in zip(hmm, tgt)
                          if a != "-" and b != "-" and a.upper() == b.upper())
            cols = sum(1 for a, b in zip(hmm, tgt) if a != "-" and b != "-")
            qlen = len(queries[qname])
            subject = _txt(top.name)
            row = {
                "subject": subject,
                "title": (reference.get(subject, {}).get("title") or "")[:200],
                "bits": round(float(top.score), 1),
                "evalue": float(top.evalue),
                "aln_aa": int(cols),
                "pident_aligned": round(100.0 * matches / cols, 1) if cols else None,
                "pident_over_query": round(100.0 * matches / qlen, 1) if qlen else None,
                # How many subjects cleared the floor at all. A gene with one hit and a
                # gene with four hundred are different findings, and the identity of the
                # best of four hundred is a statement about a well-sampled family.
                "subjects_at_this_floor": sum(1 for h in hits if h.included),
            }
            row["role"] = gene_role(row["title"])
            row["significant"] = bool(row["evalue"] < evalue
                                      and row["aln_aa"] >= MIN_ALN_AA)
            best[qname] = row
    return {"best": best, "seconds": round(time.time() - t0, 1),
            "reference_sequences": len(block)}


def _txt(v) -> str:
    if isinstance(v, (bytes, bytearray)):
        return v.decode()
    return "" if v is None else str(v)


# ------------------------------------------------------------------------------- arm two


def profiles(queries: dict[str, str], hmm: Path, threads: int, evalue: float,
             keep: int) -> dict:
    """Every family hit per ORF at BOTH operating points, graded, never one call.

    GRADED RATHER THAN A SINGLE CALL, because more than one family is hit routinely and
    collapsing that loses the finding. A multi-domain protein belongs to several families
    at once, and two families in one clan hitting the same ORF is the curators' own
    statement that they are related below the identity floor -- which is exactly the
    regime this pile sits in. So every included hit is kept, up to `keep`, ranked by bits
    per model position.

    RANKED ON BITS PER POSITION AND NOT ON BITS. A 700-position model and a 40-position
    model do not produce comparable bit scores, and an atlas ranked on raw bits puts the
    long models on top for every query -- a degenerate ranking reached through model
    length, which looks like a result until the control is read.

    TWO PASSES, NOT ONE FILTERED TWICE. The gathering pass runs with
    `bit_cutoffs="gathering"`, which is hmmer applying each family's own curated
    threshold; the E-value pass runs with no bit cutoff at all. Deriving one from the
    other is not possible in the direction that matters: hmmer's inclusion at gathering is
    per-family and per-domain, and filtering an E-value table by a gathering cutoff would
    be this script reimplementing the curators' rule.
    """
    import pyhmmer

    alpha = pyhmmer.easel.Alphabet.amino()
    seqs = [pyhmmer.easel.TextSequence(name=k.encode(), sequence=v).digitize(alpha)
            for k, v in queries.items()]
    out: dict[str, dict[str, list]] = {"gathering": {}, "evalue": {}}
    timings, models = {}, None
    for point in ("gathering", "evalue"):
        acc: dict[str, list] = collections.defaultdict(list)
        t0 = time.time()
        n_models = 0
        if seqs:
            with pyhmmer.plan7.HMMFile(str(hmm)) as fh:
                kw = {"bit_cutoffs": "gathering"} if point == "gathering" else {"E": evalue}
                for top in pyhmmer.hmmsearch(fh, seqs, cpus=threads, **kw):
                    n_models += 1
                    fam, desc = _txt(top.query.name), _txt(top.query.description)
                    length = int(top.query.M)
                    for h in top:
                        if not h.included:
                            continue
                        if point == "evalue" and float(h.evalue) >= evalue:
                            continue
                        acc[_txt(h.name)].append({
                            "family": fam,
                            "accession": _txt(top.query.accession),
                            "description": desc[:160],
                            "role": role_of(fam, desc),
                            "bits": round(float(h.score), 1),
                            "evalue": float(h.evalue),
                            "model_positions": length,
                            "bits_per_pos": round(float(h.score) / length, 4),
                        })
        for q, rows in acc.items():
            rows.sort(key=lambda r: r["bits_per_pos"], reverse=True)
            out[point][q] = rows[:keep]
            out[point][q + "\0n"] = len(rows)  # kept separately; see `graded_count`
        timings[point] = round(time.time() - t0, 1)
        models = n_models if models is None else models
    return {"hits": out, "seconds": timings, "models_searched": models}


def graded(hits: dict, point: str, orf: str) -> list:
    return hits[point].get(orf, [])


def graded_count(hits: dict, point: str, orf: str) -> int:
    """How many families the ORF hit before the list was capped.

    Reported because the cap is an operating point of this script and not of the data: an
    ORF shown with five families and an ORF shown with five of forty are different
    findings, and the second is the signature of a repeat or a promiscuous short model.
    """
    return int(hits[point].get(orf + "\0n", 0))


# --------------------------------------------------------- the remainder, against itself


def mutual_groups(queries: dict[str, str], threads: int, evalue: float) -> dict:
    """Group ORFs that no reference placed by whether they reach EACH OTHER.

    WHY SINGLE LINKAGE IS REPORTED WITH ITS COLLAPSE AND NOT TUNED UNTIL IT LOOKS GOOD.
    Connected components at a loose threshold chain through any promiscuous member and
    return one group holding everything, which reads as "the unknown pile is one family"
    and is an artefact of the threshold. So the largest component's share of the grouped
    ORFs is returned beside the count, and a reader who sees 0.9 there should read the
    grouping as collapsed. The same function is run on the shuffled arm by the caller,
    which is the null: a grouping that groups noise has grouped length and composition.

    Self hits are dropped, and a pair is kept only when BOTH directions clear the
    threshold. A one-directional hit between two ORFs of very different length is the
    asymmetry that makes a local score not a distance, and mutual-best is the cheap guard
    against it.
    """
    import pyhmmer

    alpha = pyhmmer.easel.Alphabet.amino()
    block = pyhmmer.easel.DigitalSequenceBlock(alpha)
    for k, v in queries.items():
        block.append(pyhmmer.easel.TextSequence(name=k.encode(), sequence=v).digitize(alpha))
    qs = [pyhmmer.easel.TextSequence(name=k.encode(), sequence=v).digitize(alpha)
          for k, v in queries.items()]
    directed: set[tuple[str, str]] = set()
    t0 = time.time()
    if qs and len(block):
        for hits in pyhmmer.phmmer(qs, block, cpus=threads, E=evalue):
            q = _txt(hits.query.name)
            for h in hits:
                if not h.included:
                    continue
                s = _txt(h.name)
                if s != q:
                    directed.add((q, s))
    pairs = {(a, b) for a, b in directed if (b, a) in directed}
    parent = {k: k for k in queries}

    def find(x: str) -> str:
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x

    for a, b in pairs:
        ra, rb = find(a), find(b)
        if ra != rb:
            parent[ra] = rb
    comps: dict[str, list[str]] = collections.defaultdict(list)
    for k in queries:
        comps[find(k)].append(k)
    grouped = {r: sorted(v) for r, v in comps.items() if len(v) > 1}
    sizes = sorted((len(v) for v in grouped.values()), reverse=True)
    in_groups = sum(sizes)
    return {
        "groups": grouped,
        "n_groups": len(grouped),
        "orfs_offered": len(queries),
        "orfs_in_a_group": in_groups,
        "largest_group": sizes[0] if sizes else 0,
        "largest_group_share_of_grouped": (round(sizes[0] / in_groups, 3)
                                           if in_groups else None),
        "size_histogram": dict(collections.Counter(sizes)),
        "mutual_pairs": len(pairs) // 2,
        "directed_pairs": len(directed),
        "seconds": round(time.time() - t0, 1),
        "collapse_reading": ("a largest-group share near 1.0 means single linkage has "
                             "chained the pile into one component and the grouping is "
                             "collapsed, not informative"),
    }


# ------------------------------------------------------------------------------ the call


def call_row(orf: dict, rel: dict | None, prof_ga: list, prof_ev: list, n_ga: int,
             n_ev: int, point: str) -> dict:
    """One ORF's row: every column, whether or not anything was found.

    A ROW PER ORF ASKED, which is the whole of why the call table is built from the ORF
    list and not by grouping the score frames. Queries that hit nothing are absent from a
    score frame, so a table built that way has its silent ORFs missing from every
    denominator -- measured on this exact material, that read a false-call rate of 0.707
    where the answer was 0.097, and coverage over the ORFs that answered rather than the
    ORFs that were asked. Both moved in the flattering direction at once.
    """
    prof = prof_ga if point == "gathering" else prof_ev
    top = prof[0] if prof else None
    evidence = ("both" if (top and rel and rel["significant"]) else
                "profile" if top else
                "pairwise" if (rel and rel["significant"]) else "none")
    if top:
        family_key = f"pfam:{top['family']}"
        role = top["role"] if top["role"] != "other" else (rel or {}).get("role")
    elif rel and rel["significant"]:
        family_key = f"relative:{rel['subject']}"
        role = rel["role"]
    else:
        family_key = None
        role = None
    return {
        "orf": orf["orf"],
        "contig": orf["contig"],
        "start": orf["start"],
        "end": orf["end"],
        "strand": orf["strand"],
        "aa_len": orf["aa_len"],
        "partial": orf["partial"],
        # ARM TWO, graded. `families` is the whole kept list at the reported operating
        # point; `n_families_*` is how many were hit before the cap, at both points, so
        # the operating point's effect is in the row and not only in the summary.
        "family": None if not top else top["family"],
        "family_accession": None if not top else top["accession"],
        "family_description": None if not top else top["description"],
        "family_bits": None if not top else top["bits"],
        "family_bits_per_pos": None if not top else top["bits_per_pos"],
        "family_evalue": None if not top else top["evalue"],
        "families": [{"family": r["family"], "bits_per_pos": r["bits_per_pos"],
                      "evalue": r["evalue"], "role": r["role"]} for r in prof],
        "n_families_gathering": n_ga,
        "n_families_evalue": n_ev,
        "placed_at_gathering": bool(prof_ga),
        "placed_at_evalue": bool(prof_ev),
        # ARM ONE. Both identities, named, because the local one is not a distance.
        "relative": None if not rel else rel["subject"],
        "relative_title": None if not rel else rel["title"],
        "relative_role": None if not rel else rel["role"],
        "relative_bits": None if not rel else rel["bits"],
        "relative_evalue": None if not rel else rel["evalue"],
        "relative_aln_aa": None if not rel else rel["aln_aa"],
        "relative_pident_aligned": None if not rel else rel["pident_aligned"],
        "relative_pident_over_query": None if not rel else rel["pident_over_query"],
        "relative_significant": bool(rel and rel["significant"]),
        # THE CALL. `resemblance_family` is filled by the caller for the ORFs neither arm
        # placed, from the mutual grouping, so that the precedence is visible in one place.
        "role": role,
        "evidence": evidence,
        "resemblance_family": family_key,
        "placed": family_key is not None,
    }


TABLE_COLUMNS = [
    "orf", "contig", "start", "end", "strand", "aa_len", "partial",
    "resemblance_family", "evidence", "placed", "role",
    "family", "family_accession", "family_description", "family_bits",
    "family_bits_per_pos", "family_evalue", "n_families_gathering",
    "n_families_evalue", "placed_at_gathering", "placed_at_evalue", "families_graded",
    "relative", "relative_title", "relative_role", "relative_bits", "relative_evalue",
    "relative_aln_aa", "relative_pident_aligned", "relative_pident_over_query",
    "relative_significant",
]


def write_table(rows: list[dict], path: Path) -> None:
    """The per-ORF call table, every ORF asked, as a tab-separated file.

    Written whole rather than sampled: the JSON carries a capped sample for the page and
    this is the thing a reader checks a page number against. `families_graded` flattens
    the graded list into `PF00680:0.42;PF01117:0.19` so that the overlap survives a
    spreadsheet, which is where this file gets opened.
    """
    with Path(path).open("w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=TABLE_COLUMNS, delimiter="\t",
                           extrasaction="ignore")
        w.writeheader()
        for r in rows:
            flat = dict(r)
            flat["families_graded"] = ";".join(
                f"{g['family']}:{g['bits_per_pos']}" for g in r.get("families") or [])
            w.writerow(flat)


def census(rows: list[dict], point: str) -> dict:
    """What was asked, what answered, and what answered nothing. Explicitly.

    An empty table and a search that never ran look identical, which is why every count
    here is over the ORFs ASKED and the zeros are written down rather than left to be
    inferred from a missing key.
    """
    n = len(rows)
    by_ev = collections.Counter(r["evidence"] for r in rows)
    placed_ga = sum(1 for r in rows if r["placed_at_gathering"])
    placed_ev = sum(1 for r in rows if r["placed_at_evalue"])
    pairwise_ok = sum(1 for r in rows if r["relative_significant"])
    prof_at_point = sum(1 for r in rows
                        if r["placed_at_gathering" if point == "gathering"
                           else "placed_at_evalue"])
    missed_by_pairwise = [r for r in rows if not r["relative_significant"]]
    rescued = sum(1 for r in missed_by_pairwise
                  if r["placed_at_gathering" if point == "gathering"
                     else "placed_at_evalue"])
    viral = sum(1 for r in rows if (r["role"] or "") in VIRAL_ROLES)
    idents = [r["relative_pident_over_query"] for r in rows
              if r["relative_significant"] and r["relative_pident_over_query"] is not None]
    idents.sort()
    return {
        "orfs_asked": n,
        "contigs_asked": len({r["contig"] for r in rows}),
        "reported_operating_point": point,
        "pairwise_significant": pairwise_ok,
        "pairwise_share": round(pairwise_ok / n, 4) if n else None,
        "profile_placed_at_gathering": placed_ga,
        "profile_placed_at_evalue": placed_ev,
        "profile_share_at_gathering": round(placed_ga / n, 4) if n else None,
        "profile_share_at_evalue": round(placed_ev / n, 4) if n else None,
        "profile_placed_at_reported_point": prof_at_point,
        "pairwise_misses": len(missed_by_pairwise),
        "profile_rescues_of_pairwise_misses": rescued,
        "rescue_share": (round(rescued / len(missed_by_pairwise), 4)
                         if missed_by_pairwise else None),
        "evidence": {k: by_ev.get(k, 0) for k in ("both", "profile", "pairwise", "none")},
        "placed": sum(1 for r in rows if r["placed"]),
        "unplaced": sum(1 for r in rows if not r["placed"]),
        "viral_role_calls": viral,
        "viral_role_share": round(viral / n, 4) if n else None,
        "nearest_identity_over_query": {
            "n": len(idents),
            "median": idents[len(idents) // 2] if idents else None,
            "min": idents[0] if idents else None,
            "max": idents[-1] if idents else None,
            "note": "identity over the whole query, not over the aligned span. The "
                    "aligned-span figure is in the table beside it and runs higher: a "
                    "pair sharing one conserved motif aligns over that motif and reads "
                    "100% there.",
        },
    }


def families_table(rows: list[dict]) -> list[dict]:
    """The resemblance families themselves: one row per family, largest first."""
    acc: dict[str, dict] = {}
    for r in rows:
        key = r["resemblance_family"] or "unplaced"
        # WHAT THE FAMILY IS, OR NOTHING. A row carries `relative_title` whenever the
        # pairwise arm returned anything at all, including a hit that did not clear the
        # floor, so reading it unconditionally would caption the UNPLACED bucket and the
        # mutual-resemblance groups with the name of a virus nothing was placed against.
        # That is the one caption on this table a reader would act on.
        if r.get("family_description"):
            desc = r["family_description"]
        elif r["evidence"] in ("pairwise", "both"):
            desc = r.get("relative_title")
        else:
            desc = None
        rec = acc.setdefault(key, {"resemblance_family": key, "orfs": 0,
                                   "contigs": set(), "roles": collections.Counter(),
                                   "evidence": collections.Counter(),
                                   "description": desc})
        rec["orfs"] += 1
        rec["contigs"].add(r["contig"])
        rec["roles"][r["role"] or "not called"] += 1
        rec["evidence"][r["evidence"]] += 1
    out = []
    for rec in acc.values():
        out.append({**rec, "contigs": len(rec["contigs"]),
                    "roles": dict(rec["roles"]), "evidence": dict(rec["evidence"]),
                    "kind": rec["resemblance_family"].split(":")[0]})
    out.sort(key=lambda r: (-r["orfs"], r["resemblance_family"]))
    return out


# ----------------------------------------------------------------------------- the arms


def shuffle_arm_counting_refusals(contigs: dict[str, str], rng: random.Random) -> dict:
    """`shuffle_control.shuffle_arm`, one contig at a time, counting what it refuses.

    WHY THE LOOP IS HERE AND NOT IN THE SHARED MODULE. `dinuc_shuffle` raises on a
    sequence whose Eulerian walk dead-ends, and `shuffle_arm` lets that out on purpose:
    swallowing it inside the shared module would drop exactly the repetitive inputs that
    throw chance alignments, biasing the null in a direction nobody measured. Its
    docstring says a caller that needs to continue must catch and count it ITSELF, in its
    own code, where a reader can see it. This pile is 24,442 contigs of wastewater
    assembly and some of them are low-complexity, so this caller does need to continue --
    and the count is in the output, because a null's refusal rate is the number that made
    the last shuffle bug visible.

    The shared function is still what shuffles: one call per contig, so a refusal names
    the contig it came from and the generator is consumed in input order, which is what
    makes a seed reproduce.
    """
    out, refused = {}, []
    for name, seq in contigs.items():
        try:
            one = shuffle_control.shuffle_arm({name: seq}, rng, kind="dinuc")
        except shuffle_control.ShuffleFailed as exc:
            refused.append({"contig": name, "nt": len(seq), "why": str(exc)[:160]})
            continue
        out.update(one["shuffled"])
    return {
        "shuffled": out,
        "offered": len(contigs),
        "shuffled_count": len(out),
        "refused_by_the_walk": len(refused),
        "refused_examples": refused[:10],
        "dropped_identical": len(contigs) - len(out) - len(refused),
        "reading": ("`refused_by_the_walk` is a contig the dinucleotide shuffle could not "
                    "produce a valid null for and `dropped_identical` is one whose "
                    "shuffle came back as itself. Both are absent from the null, so the "
                    "null is over `shuffled_count` contigs and not over the pile."),
    }


def orfs_of(seqs: dict[str, str], min_aa: int) -> list[dict]:
    return call_orfs(seqs, min_aa)


def run_arm(name: str, seqs: dict[str, str], args, reference: dict, point: str) -> dict:
    """One arm end to end: ORFs, both searches, the rows, the census.

    The arms are not three code paths. The shuffled and non-viral arms are only readable
    as controls if they went through exactly what the real arm went through, including the
    ORF caller, so there is one function and the arm's name is a label.
    """
    orfs = orfs_of(seqs, args.min_aa)
    queries = {o["orf"]: o["aa"] for o in orfs}
    rel = pairwise(queries, reference, args.threads, args.pairwise_evalue)
    prof = profiles(queries, args.pfam, args.threads, args.profile_evalue,
                    args.max_families)
    rows = []
    for o in orfs:
        rows.append(call_row(
            o, rel["best"].get(o["orf"]),
            graded(prof["hits"], "gathering", o["orf"]),
            graded(prof["hits"], "evalue", o["orf"]),
            graded_count(prof["hits"], "gathering", o["orf"]),
            graded_count(prof["hits"], "evalue", o["orf"]),
            point))
    unplaced = {r["orf"]: queries[r["orf"]] for r in rows if not r["placed"]}
    # ALL-AGAINST-ALL IS QUADRATIC, so the size it was run at is an operating point and
    # not running it is a state the output has to be able to report. Above the cap the
    # grouping is recorded as not run WITH the count, rather than started and left to
    # run for hours on a pile nobody chose to group: a run directory holding no groups
    # because the step was skipped and one holding no groups because nothing grouped are
    # otherwise the same directory.
    if len(unplaced) > args.group_max:
        groups = {
            "groups": {}, "n_groups": None, "orfs_offered": len(unplaced),
            "orfs_in_a_group": None, "largest_group": None,
            "largest_group_share_of_grouped": None, "size_histogram": {},
            "mutual_pairs": None, "directed_pairs": None, "seconds": 0.0,
            "not_run": f"{len(unplaced)} unplaced genes is above --group-max "
                       f"({args.group_max}); the grouping is all-against-all and so "
                       f"quadratic in this count. Raise the cap on purpose or narrow "
                       f"the pile with --min-contig-nt.",
            "collapse_reading": "not run, so there is no collapse to read",
        }
    else:
        groups = mutual_groups(unplaced, args.threads, args.group_evalue)
    label = {}
    for i, (_root, members) in enumerate(
            sorted(groups["groups"].items(), key=lambda kv: (-len(kv[1]), kv[0])), start=1):
        for m in members:
            label[m] = f"group:{i}"
    for r in rows:
        if not r["placed"] and r["orf"] in label:
            # A GROUP IS A PLACEMENT OF A DIFFERENT KIND, and it is marked as one. The
            # ORF is still unplaced against every reference, which is what `evidence`
            # says; what it has gained is the other contigs out of the same water that
            # carry the same unknown thing.
            r["resemblance_family"] = label[r["orf"]]
            r["evidence"] = "orf_group"
    return {
        "arm": name,
        "contigs": len(seqs),
        "orfs": rows,
        "census": census(rows, point),
        "families": families_table(rows),
        "groups": {k: v for k, v in groups.items() if k != "groups"},
        "timings_seconds": {"pairwise": rel["seconds"], "profile": prof["seconds"],
                            "grouping": groups["seconds"]},
        "models_searched": prof["models_searched"],
    }


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--contigs", type=Path, required=True,
                    help="the unidentified pile, or a whole assembly with --names")
    ap.add_argument("--names", type=Path,
                    help="a run's contigs.jsonl, naming the contigs to keep")
    ap.add_argument("--pfam", type=Path, required=True, help="Pfam-A.hmm")
    ap.add_argument("--viral-proteins", type=Path, required=True,
                    help="the published protein set the pairwise arm searches")
    ap.add_argument("--nonviral", type=Path,
                    help="non-viral nucleotide sequence: the arm that says what the path "
                         "reads on real sequence for the wrong reason")
    ap.add_argument("--min-contig-nt", type=int, default=None,
                    help="a length floor on the pile, which is an operating point and is "
                         "recorded as one; absent, every contig offered is used")
    ap.add_argument("--min-aa", type=int, default=60)
    ap.add_argument("--profile-evalue", type=float, default=1e-3)
    ap.add_argument("--pairwise-evalue", type=float, default=1e-3)
    ap.add_argument("--group-evalue", type=float, default=1e-5)
    ap.add_argument("--group-max", type=int, default=5000,
                    help="the largest unplaced pile the all-against-all grouping will "
                         "run on. Above it the grouping is recorded as not run with the "
                         "count, because it is quadratic and a skipped step must not "
                         "look like a step that found nothing.")
    ap.add_argument("--max-families", type=int, default=5)
    ap.add_argument("--report-at", choices=("gathering", "evalue"), default="gathering",
                    help="which operating point the single `resemblance_family` column "
                         "is read at. BOTH are measured and both are in every census; "
                         "this names the one the page's single call comes from.")
    ap.add_argument("--rows-in-json", type=int, default=600,
                    help="how many per-ORF rows the JSON carries for the page. The whole "
                         "table is always written to --table.")
    ap.add_argument("--threads", type=int, default=4)
    ap.add_argument("--seed", type=int, default=1)
    ap.add_argument("--work", type=Path, required=True)
    ap.add_argument("--out", type=Path, required=True)
    ap.add_argument("--table", type=Path, help="the per-ORF call table (TSV). Defaults to "
                                               "family_calls_s{seed}.tsv beside --out")
    args = ap.parse_args()
    args.work.mkdir(parents=True, exist_ok=True)
    args.out.parent.mkdir(parents=True, exist_ok=True)
    table = args.table or args.out.parent / f"family_calls_s{args.seed}.tsv"

    for label, path in (("--pfam", args.pfam), ("--viral-proteins", args.viral_proteins)):
        if not Path(path).exists():
            raise FamilySortError(
                f"{label} {path} does not exist. Refusing to run one arm and report the "
                f"other: an arm that did not run and an arm that found nothing look "
                f"identical in the output, and that distinction has cost a claim here.")

    t_start = time.time()
    reference = read_fasta_with_titles(args.viral_proteins)
    if not reference:
        raise FamilySortError(f"{args.viral_proteins} holds no sequences")

    keep = wanted_names(args.names)
    contigs = {k: v["seq"] for k, v in read_fasta_with_titles(args.contigs).items()}
    offered = len(contigs)
    if keep is not None:
        contigs = {k: v for k, v in contigs.items() if k in keep}
    selected_by_name = len(contigs)
    if args.min_contig_nt:
        contigs = {k: v for k, v in contigs.items() if len(v) >= args.min_contig_nt}
    if not contigs:
        raise FamilySortError(
            "no contigs left after selection. That is a property of the arguments, not "
            "of the water, and reporting it as an empty family table would read as the "
            "second.")

    rng = random.Random(args.seed)
    shuffled = shuffle_arm_counting_refusals(contigs, rng)

    arms = {"real": run_arm("real", contigs, args, reference, args.report_at)}
    arms["shuffled"] = run_arm("shuffled", shuffled["shuffled"], args, reference,
                               args.report_at)
    if args.nonviral:
        nv = {k: v["seq"] for k, v in read_fasta_with_titles(args.nonviral).items()}
        arms["nonviral"] = run_arm("nonviral", nv, args, reference, args.report_at)
    else:
        arms["nonviral"] = {
            "arm": "nonviral", "not_run":
                "no --nonviral sequence was given. The shuffled arm says what the path "
                "reads on no information; it cannot say what it reads on REAL sequence "
                "for the wrong reason, which is the bias the viral-role share carries. "
                "Without this arm that share has a direction (up) and no control."}

    rows = arms["real"]["orfs"]
    write_table(rows, table)

    hmm_text_head = ""
    with Path(args.pfam).open() as fh:
        for line in fh:
            if line.startswith(("HMMER3", "NAME")):
                hmm_text_head += line.strip() + " | "
            if len(hmm_text_head) > 120:
                break

    def arm_summary(a: dict) -> dict:
        if "not_run" in a:
            return {"not_run": a["not_run"]}
        return {"contigs": a["contigs"], "census": a["census"], "groups": a["groups"],
                "timings_seconds": a["timings_seconds"]}

    doc = {
        "what_this_is": ("the contigs that assembled and could not be identified, sorted "
                         "into resemblance families: what each ORF resembles, by which "
                         "arm, at what identity, and an explicit bucket for the ones "
                         "nothing reached."),
        "question": ("'unidentified' is one word over four findings: a named relative at "
                     "real distance, a curated family with no relative, a thing that "
                     "resembles only other contigs out of this water, and a thing that "
                     "resembles nothing measured. Which is each one?"),
        "not_a_novelty_score": ("both arms are searches. A search answers whether "
                                "something is already known and cannot answer whether it "
                                "is new, because score ordering tracks database "
                                "proximity (SPEC 1.1). Nothing here ranks on novelty."),
        "parameters": {
            "min_aa": args.min_aa, "min_contig_nt": args.min_contig_nt,
            "max_families": args.max_families, "threads": args.threads,
            "seed": args.seed, "report_at": args.report_at,
            "contigs_offered": offered, "contigs_selected_by_name": selected_by_name,
            "contigs_scored": len(contigs),
            "names_file": str(args.names) if args.names else None,
            "orf_caller": "pyrodigal, meta mode, via divergent_contig_workup.call_orfs",
        },
        "operating_points": {
            "profile_gathering": ("Pfam's own curated per-family gathering cutoff, "
                                  "applied by hmmer. This is what 'in this family' "
                                  "officially means."),
            "profile_evalue": args.profile_evalue,
            "pairwise_evalue": args.pairwise_evalue,
            "group_evalue": args.group_evalue,
            "group_max": args.group_max,
            "min_aln_aa": MIN_ALN_AA,
            "why_both_profile_points": ("the choice dominates the answer. Every profile "
                                        "count in this file is given at both, and the "
                                        "single call column says which one it was read "
                                        "at."),
        },
        "atlas": {
            "path": provenance.rel(args.pfam),
            "sha256_16": sha16(args.pfam),
            "header": hmm_text_head,
            "models_searched": arms["real"].get("models_searched"),
            "engine": f"pyhmmer=={__import__('pyhmmer').__version__}",
            "why_size_matters": ("'hits no family' always means 'no family in this "
                                 "atlas', so the atlas identity belongs in the manifest "
                                 "rather than in a reader's assumption."),
        },
        "pairwise_reference": {
            "path": provenance.rel(args.viral_proteins),
            "sha256_16": sha16(args.viral_proteins),
            "sequences": len(reference),
            "engine": f"pyhmmer=={__import__('pyhmmer').__version__}",
            "what_it_is": ("the published protein set. The accuracy figures quoted for "
                           "this arm in cognate were measured against reviewed viral "
                           "proteins with every hit at or above 30% identity discarded; "
                           "they are not re-measured here and are not claims about this "
                           "reference set."),
        },
        "arms": {k: arm_summary(v) for k, v in arms.items()},
        "controls": {
            "shuffled": {
                "what_it_says": "what the whole path reads on sequence carrying no "
                                "information, the ORF caller included.",
                "kind": "dinucleotide-preserving shuffle of the CONTIGS",
                "module": "experiments/shuffle_control.py, imported",
                "offered": shuffled["offered"],
                "shuffled": shuffled["shuffled_count"],
                "dropped_identical": shuffled["dropped_identical"],
                "refused_by_the_walk": shuffled["refused_by_the_walk"],
                "refused_examples": shuffled["refused_examples"],
                "reading": shuffled["reading"],
                "census_note": ("a drop rate is not a perturbation to ignore: 2.85% of "
                                "contigs falling through a broken walk once supplied 304 "
                                "of 304 of a null's significant hits."),
            },
            "nonviral": {
                "what_it_says": "what the path reads on real sequence for the wrong "
                                "reason, which no shuffle can say.",
                "calibrated_quantity": ("the share of ORFs landing in a family whose name "
                                        "carries a viral role, not the share getting any "
                                        "family: Pfam is a cellular resource and a "
                                        "bacterial helicase call is correct, not false."),
                "viral_roles": list(VIRAL_ROLES),
                "source": str(args.nonviral) if args.nonviral else None,
            },
            "grouping_null": ("the mutual grouping is run on the shuffled arm too. A "
                              "grouping that also groups noise has grouped length and "
                              "composition."),
        },
        "bias": {
            "profile_placement": ("biased UP on real non-viral sequence, because Pfam is "
                                 "overwhelmingly cellular. The control that removes it is "
                                 "the non-viral arm's viral-role share."),
            "pairwise_identity": ("biased UP by local alignment: a pair sharing one "
                                  "conserved motif aligns over that motif and reads 100% "
                                  "there. No control removes it, so both identities are "
                                  "reported and named, and the over-query one is the one "
                                  "that behaves like a distance."),
            "mutual_grouping": ("biased towards one large component at a loose threshold, "
                                "because single linkage chains. The largest-group share "
                                "is reported beside the count; no control removes it."),
            "the_whole_pile": ("this pile is what four reference databases could not "
                               "identify, so it is selected for being hard for exactly "
                               "the kind of search both arms run. Every placement share "
                               "here is therefore a floor on what a richer reference "
                               "would place and says nothing about what is new."),
        },
        "census": arms["real"]["census"],
        "families": arms["real"]["families"],
        "table": {"path": provenance.rel(table), "columns": TABLE_COLUMNS,
                  "rows": len(rows),
                  "note": "every ORF asked has a row here, including the ones nothing "
                          "found: a rate's denominator is the ask, not the response."},
        "orfs_total": len(rows),
        "orfs_shown": min(len(rows), args.rows_in_json),
        # Sorted, not sampled: the page shows the families with the most ORFs behind them
        # first, and a reader who wants the rest has the table. A random sample would make
        # the page's first row depend on the seed for no measurement's sake.
        "orfs": sorted(rows, key=lambda r: (not r["placed"], r["contig"], r["start"])
                       )[:args.rows_in_json],
        "wall_seconds": round(time.time() - t_start, 1),
        **provenance.provenance(__file__),
    }
    args.out.write_text(json.dumps(doc, indent=1, default=str) + "\n")
    print(json.dumps({"out": str(args.out), "table": str(table),
                      "census": doc["census"],
                      "shuffled": arms["shuffled"]["census"] if "census" in arms["shuffled"]
                      else arms["shuffled"],
                      "nonviral": (arms["nonviral"]["census"]
                                   if "census" in arms["nonviral"] else arms["nonviral"])},
                     indent=1, default=str))


if __name__ == "__main__":
    main()
