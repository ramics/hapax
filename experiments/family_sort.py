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
        # THE MODEL'S OWN LENGTH, in the row because bits per position is a ratio and a
        # bar read off it is meaningless without the denominator it came from: the
        # loudest bits-per-position score a shuffled null reaches is set by the shortest
        # model in the atlas, and comparing it to a call on a 300-position model is not a
        # comparison. `bpp_bar_for` below uses this to refuse that comparison.
        "family_model_positions": None if not top else top["model_positions"],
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
    "family_bits_per_pos", "family_model_positions", "family_evalue",
    "n_families_gathering",
    "n_families_evalue", "placed_at_gathering", "placed_at_evalue", "families_graded",
    "relative", "relative_title", "relative_role", "relative_bits", "relative_evalue",
    "relative_aln_aa", "relative_pident_aligned", "relative_pident_over_query",
    "relative_significant",
    # THE BAND-CALIBRATED CALL. `placed_band_calibrated` is empty in a band whose null was
    # too thin to set a bar, and False in a band where the call did not clear one; the two
    # are different findings and the band census counts them apart.
    "aa_band", "profile_bar_bits", "profile_bar_bits_per_pos", "pairwise_bar_bits",
    "clears_bar_bits", "clears_bar_bits_per_pos", "bits_per_pos_bar_comparable",
    "clears_bar_bits_per_pos_band_wide", "profile_beats_band_null",
    "pairwise_beats_band_null", "placed_band_calibrated",
    "placed_band_calibrated_band_wide",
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


# ------------------------------------------------- length bands, and a null inside each

#: Gene-length band edges, in amino acids. Banded on GENE length rather than on contig
#: length because gene length is what drives placement: a profile scores a query against a
#: family's position-specific variation, and a 70-residue query offers a fifth of the
#: positions a 400-residue one does for the same model. Measured on the pile this stage
#: was first run on, placement at the gathering cutoff runs from a few per cent at or
#: below 150 aa to roughly half above 400, so a single pile-wide null is calibrated almost
#: entirely by the long genes and is far too loose for the short ones -- which is the whole
#: reason the floor could not simply be lowered and the old census reread. Edges are fixed
#: here, before any run, from the pile's own gene-length histogram, so that no band is
#: thinner than the null it needs; they are not tuned against an arm's output.
AA_BAND_EDGES = (100, 150, 250, 400)

#: Contig-length band edges, in nucleotides. This is the REPORTING axis and not the
#: calibration axis: the floor the stage refuses below is a contig-length parameter, so
#: "what did lowering it buy" is a contig-length question and has to be answered in the
#: same units the floor is stated in. The lowest edge is 499 and not the floor itself
#: because the floor is an argument: a run at a different floor must still produce a
#: census whose first band holds everything below the second edge, rather than a band
#: labelled after a parameter and silently holding sequence from outside it. 299 is an
#: edge rather than a floor because a contig-length floor turns out to be redundant with
#: the amino-acid one: 176 of the 327 contigs in this pile under 300 nt carry a gene of at
#: least 60 residues, so a 300 nt floor discards 176 genes for a reason that is about the
#: contig and not about the query the search actually sees. The band boundary keeps the
#: question "what is below 300 nt" answerable without making it a refusal.
NT_BAND_EDGES = (299, 499, 749, 999, 1999)

#: The fewest null genes a band's threshold may be read from. Below it the band is
#: recorded as UNCALIBRATED and its calls are left out of the calibrated census rather
#: than counted against a pile-wide threshold -- the fallback is the bug (CLAUDE.md), and
#: the fallback available here is exactly the one this whole section exists to remove.
MIN_NULL_PER_BAND = 30

#: How far apart two Pfam models' lengths may be and still have comparable bits-per-
#: position scores, as a multiplicative window either side. Bits per position is a ratio
#: whose denominator varies across the atlas by nearly two orders of magnitude, so a
#: MAXIMUM over it is set by the shortest model the null happened to hit -- measured on
#: this pile, one 13-position low-complexity repeat (`CXCXC`, PF03128) was the only null
#: placement above the curated cutoff in the 101-150 aa band, and its 1.2737 bits per
#: position withdrew 1,557 of that band's 1,758 real calls, whose models have a median
#: length of 127 positions and only 3 of which sit on a model that short. A bar that
#: withdraws nearly everything because of the one thing it cannot be compared to is not a
#: control, so the bits-per-position channel judges a call only against null placements
#: on models of comparable length, and declines where the null offers none. Two is the
#: window because it is the coarsest that still separates the atlas's short repeats from
#: its domains; it is fixed here rather than fitted, and the band-wide reading is reported
#: beside the matched one so the stricter number cannot be hidden by the choice.
MODEL_LENGTH_FACTOR = 2.0


def bpp_bar_for(model_positions, null_hits: list[tuple], 
                factor: float = MODEL_LENGTH_FACTOR):
    """The bits-per-position bar a call of this model length may be judged against.

    The maximum over the null placements whose own model is within `factor` either side,
    or None when the null placed nothing on a comparable model -- in which case the
    channel declines rather than falling back on the band-wide maximum. The fallback is
    the bug (CLAUDE.md), and here the fallback is a bar from a model an order of magnitude
    shorter than the call it would withdraw.

    Returning None is NOT a free pass: the raw-bits bar and Pfam's curated gathering
    cutoff both still apply to the call. What declines is one of the two profile bars.
    """
    if model_positions is None:
        return None
    m = float(model_positions)
    near = [bpp for bpp, pos in null_hits
            if pos is not None and m / factor <= float(pos) <= m * factor]
    return max(near) if near else None


def band_label(value: int, edges: tuple[int, ...]) -> str:
    """Which band a length falls in, as the label that is also the sort key's source.

    Labels are built from the edges rather than written out, so that an edge cannot be
    changed in one place and not the other -- a band labelled `151-250` that actually
    holds 151-300 is the kind of silent disagreement this repo has had to withdraw a
    claim over.
    """
    lo = None
    for e in edges:
        if value <= e:
            return f"<={e}" if lo is None else f"{lo + 1}-{e}"
        lo = e
    return f"{edges[-1] + 1}+"


def band_order(edges: tuple[int, ...]) -> list[str]:
    """Every band label an edge set can produce, shortest first, including empty ones.

    Returned whole so that a band holding nothing appears in the census as a zero rather
    than as a missing key. A band absent from a table and a band nothing landed in look
    identical to a reader, and the short bands are precisely where a reader expects to
    find a zero.
    """
    out, lo = [], None
    for e in edges:
        out.append(f"<={e}" if lo is None else f"{lo + 1}-{e}")
        lo = e
    out.append(f"{edges[-1] + 1}+")
    return out


def band_thresholds(null_rows: list[dict], point: str,
                    min_null: int = MIN_NULL_PER_BAND) -> dict:
    """Per gene-length band: what the shuffled arm reached, and the bar that sets.

    WHY A THRESHOLD PER BAND AND NOT ONE FOR THE PILE. The quantity being calibrated is
    "does a score this high happen on sequence carrying no information", and the answer
    depends on the length of the query as much as on the atlas. One pile-wide bar is set
    by whichever band has the longest genes and the loudest noise, and applying it to the
    short bands either waves through their calls or throws them all away; neither is a
    measurement. So the bar is the loudest thing the null reached IN THE SAME BAND.

    THE BAR IS THE NULL'S MAXIMUM, which is deliberately the most conservative reading
    available and has a known cost: a maximum rises with the number of null genes, so a
    band with more null genes gets a higher bar for no reason to do with the sequence.
    Both the bar and the count it was taken from are therefore returned, and a bar read
    from fewer than `min_null` genes is marked UNCALIBRATED and used for nothing. The
    softer alternative -- a high quantile -- would let through the tail this is here to
    exclude, and the softest -- the pile-wide rate -- is the thing being replaced.

    A BAND WHOSE NULL REACHED NOTHING IS NOT UNCALIBRATED. It is the clean case: the
    curated gathering cutoff was itself sufficient in that band, `null_max_bits` is None,
    and every real call in the band stands on the cutoff alone. That distinction matters
    because it is the difference between "no bar was needed" and "no bar could be set",
    and an output that wrote both as a blank would have hidden the second.

    Both arms get their own bar from the same null genes. A pairwise bitscore against a
    722,823-sequence protein set and a profile bitscore against a 53,275-model atlas are
    not the same scale and cannot share a threshold.

    THE PROFILE ARM GETS TWO BARS AND HAS TO CLEAR BOTH, for the reason this script
    already gives for ranking on bits per model position rather than on bits: a
    700-position model and a 40-position model do not produce comparable bit scores. A bar
    read from raw bits alone is set by whichever long model the null happened to hit, and
    no short-model call can clear it however good it is; a bar read from bits per position
    alone is set by short models and lets a weak hit on a long one through. Neither is
    wrong and they bite on different calls, so both are returned, a call must clear both,
    and the census reports how many each withdrew -- a single bar would have hidden which
    statistic was doing the work.
    """
    placed_key = "placed_at_gathering" if point == "gathering" else "placed_at_evalue"
    acc: dict[str, dict] = {}
    for label in band_order(AA_BAND_EDGES):
        acc[label] = {"band": label, "null_genes": 0,
                      "null_placed_at_gathering": 0, "null_placed_at_evalue": 0,
                      "null_pairwise_significant": 0,
                      "_prof_bits": [], "_prof_bpp": [], "_rel_bits": []}
    for r in null_rows:
        b = acc[band_label(int(r["aa_len"]), AA_BAND_EDGES)]
        b["null_genes"] += 1
        if r["placed_at_gathering"]:
            b["null_placed_at_gathering"] += 1
        if r["placed_at_evalue"]:
            b["null_placed_at_evalue"] += 1
        if r[placed_key] and r["family_bits"] is not None:
            b["_prof_bits"].append(float(r["family_bits"]))
            if r["family_bits_per_pos"] is not None:
                # Carried as a PAIR with the model's own length, because the bar read off
                # it is only applicable to calls on models of comparable length. See
                # `bpp_bar_for` and MODEL_LENGTH_FACTOR.
                b["_prof_bpp"].append((float(r["family_bits_per_pos"]),
                                       r.get("family_model_positions")))
        if r["relative_significant"]:
            b["null_pairwise_significant"] += 1
            if r["relative_bits"] is not None:
                b["_rel_bits"].append(float(r["relative_bits"]))
    out = {}
    for label, b in acc.items():
        n = b["null_genes"]
        prof_bits, rel_bits = b.pop("_prof_bits"), b.pop("_rel_bits")
        prof_bpp = sorted(b.pop("_prof_bpp"), reverse=True)
        out[label] = {
            **b,
            "null_false_call_rate_at_gathering": (round(b["null_placed_at_gathering"] / n, 4)
                                                  if n else None),
            "null_false_call_rate_at_evalue": (round(b["null_placed_at_evalue"] / n, 4)
                                               if n else None),
            "null_pairwise_false_call_rate": (round(b["null_pairwise_significant"] / n, 4)
                                              if n else None),
            "profile_bar_bits": round(max(prof_bits), 1) if prof_bits else None,
            "profile_bar_bits_per_pos": (round(max(x[0] for x in prof_bpp), 4)
                                         if prof_bpp else None),
            "profile_bar_bits_per_pos_set_by_model_positions": (
                max(prof_bpp)[1] if prof_bpp else None),
            # The rows the per-call bits-per-position bar is read from, each with the
            # model length that makes it comparable or not. In the output so the bar any
            # one call faced is recomputable without re-running the null arm.
            "profile_bpp_null_hits": [[bpp, pos] for bpp, pos in prof_bpp],
            "model_length_factor": MODEL_LENGTH_FACTOR,
            "pairwise_bar_bits": round(max(rel_bits), 1) if rel_bits else None,
            "calibrated": bool(n >= min_null),
            "min_null_per_band": min_null,
            "reading": ("UNCALIBRATED: fewer than the required null genes landed in this "
                        "band, so no bar could be set and its calls are counted nowhere"
                        if n < min_null else
                        "the null reached nothing above the curated cutoff in this band, "
                        "so the cutoff is the bar and every call in the band stands on it"
                        if not prof_bits else
                        "the bar is the loudest score the null reached in this band; a "
                        "real call at or below it is not counted"),
        }
    return out


def apply_band_calibration(rows: list[dict], thresholds: dict, point: str) -> None:
    """Write each real row's band, its band's bar, and whether it cleared it. In place.

    `placed_band_calibrated` is None and not False in an uncalibrated band, because "this
    gene's call did not clear the bar" and "this gene's band has no bar" are different
    findings and a reader summing a boolean column would add them together. Every census
    below counts the three states separately for that reason.
    """
    for r in rows:
        label = band_label(int(r["aa_len"]), AA_BAND_EDGES)
        t = thresholds[label]
        r["aa_band"] = label
        r["profile_bar_bits"] = t["profile_bar_bits"]
        # THE BAND-WIDE MAXIMUM and the bar this call may actually be judged against
        # are different numbers, and the row carries the second. See MODEL_LENGTH_FACTOR
        # for why the first withdraws calls it cannot be compared to.
        bar_bpp = bpp_bar_for(r.get("family_model_positions"),
                              t.get("profile_bpp_null_hits") or [],
                              t.get("model_length_factor", MODEL_LENGTH_FACTOR))
        r["profile_bar_bits_per_pos"] = bar_bpp
        r["bits_per_pos_bar_comparable"] = bar_bpp is not None
        r["pairwise_bar_bits"] = t["pairwise_bar_bits"]
        placed_key = "placed_at_gathering" if point == "gathering" else "placed_at_evalue"
        if not t["calibrated"]:
            r["profile_beats_band_null"] = None
            r["pairwise_beats_band_null"] = None
            r["placed_band_calibrated"] = None
            r["clears_bar_bits"] = None
            r["clears_bar_bits_per_pos"] = None
            r["clears_bar_bits_per_pos_band_wide"] = None
            r["placed_band_calibrated_band_wide"] = None
            continue
        prof_ok = bool(
            r[placed_key] and r["family_bits"] is not None
            and (t["profile_bar_bits"] is None
                 or float(r["family_bits"]) > t["profile_bar_bits"])
            and (bar_bpp is None
                 or (r["family_bits_per_pos"] is not None
                     and float(r["family_bits_per_pos"]) > bar_bpp)))
        rel_ok = bool(r["relative_significant"] and r["relative_bits"] is not None
                      and (t["pairwise_bar_bits"] is None
                           or float(r["relative_bits"]) > t["pairwise_bar_bits"]))
        r["profile_beats_band_null"] = prof_ok
        # WHICH BAR BIT, recorded per row so the census can say which statistic did the
        # work rather than only that a call was withdrawn.
        r["clears_bar_bits"] = bool(
            r[placed_key] and r["family_bits"] is not None
            and (t["profile_bar_bits"] is None
                 or float(r["family_bits"]) > t["profile_bar_bits"]))
        r["clears_bar_bits_per_pos"] = bool(
            r[placed_key] and r["family_bits_per_pos"] is not None
            and (bar_bpp is None or float(r["family_bits_per_pos"]) > bar_bpp))
        # THE STRICTER READING, kept per row rather than only described, because the
        # choice to match on model length restores calls and therefore runs in the
        # direction that flatters the result. Both numbers are reported; neither is the
        # only one a reader is given. (cognate: serve the baseline.)
        wide = t["profile_bar_bits_per_pos"]
        r["clears_bar_bits_per_pos_band_wide"] = bool(
            r[placed_key] and r["family_bits_per_pos"] is not None
            and (wide is None or float(r["family_bits_per_pos"]) > wide))
        r["pairwise_beats_band_null"] = rel_ok
        r["placed_band_calibrated"] = bool(prof_ok or rel_ok)
        r["placed_band_calibrated_band_wide"] = bool(
            rel_ok or (r["clears_bar_bits"] and r["clears_bar_bits_per_pos_band_wide"]))


def band_census(rows: list[dict], thresholds: dict, point: str) -> list[dict]:
    """One row per gene-length band: asked, placed raw, placed over the band's null.

    The raw column and the calibrated column are both here on purpose. The gap between
    them IS the result of lowering the floor: a short band where the two are far apart is
    a band whose placements were mostly reachable by noise, and reporting only the raw
    number there is the failure this section was written to prevent.
    """
    placed_key = "placed_at_gathering" if point == "gathering" else "placed_at_evalue"
    out = []
    for label in band_order(AA_BAND_EDGES):
        band = [r for r in rows if r["aa_band"] == label]
        n = len(band)
        raw = sum(1 for r in band if r[placed_key])
        raw_any = sum(1 for r in band if r[placed_key] or r["relative_significant"])
        cal = sum(1 for r in band if r["placed_band_calibrated"] is True)
        cal_wide = sum(1 for r in band
                       if r["placed_band_calibrated_band_wide"] is True)
        t = thresholds[label]
        out.append({
            "aa_band": label,
            "genes_asked": n,
            "placed_profile_raw": raw,
            "placed_profile_raw_share": round(raw / n, 4) if n else None,
            "placed_either_arm_raw": raw_any,
            "placed_either_arm_raw_share": round(raw_any / n, 4) if n else None,
            "placed_calibrated": None if not t["calibrated"] else cal,
            "placed_calibrated_share": (None if not t["calibrated"] or not n
                                        else round(cal / n, 4)),
            "placed_calibrated_band_wide": None if not t["calibrated"] else cal_wide,
            "placed_calibrated_band_wide_share": (
                None if not t["calibrated"] or not n else round(cal_wide / n, 4)),
            "lost_to_the_band_null": None if not t["calibrated"] else raw_any - cal,
            "unknown_after_calibration": None if not t["calibrated"] else n - cal,
            "null_genes": t["null_genes"],
            "null_false_call_rate_at_gathering": t["null_false_call_rate_at_gathering"],
            "null_false_call_rate_at_evalue": t["null_false_call_rate_at_evalue"],
            "profile_bar_bits": t["profile_bar_bits"],
            "profile_bar_bits_per_pos": t["profile_bar_bits_per_pos"],
            "pairwise_bar_bits": t["pairwise_bar_bits"],
            "withdrawn_by_the_bits_bar": (
                None if not t["calibrated"]
                else sum(1 for r in band if r[placed_key]
                         and r["clears_bar_bits"] is False)),
            "withdrawn_by_the_bits_per_pos_bar": (
                None if not t["calibrated"]
                else sum(1 for r in band if r[placed_key]
                         and r["clears_bar_bits_per_pos"] is False)),
            "withdrawn_by_the_bits_per_pos_bar_band_wide": (
                None if not t["calibrated"]
                else sum(1 for r in band if r[placed_key]
                         and r["clears_bar_bits_per_pos_band_wide"] is False)),
            # Calls the null could not speak to on this channel: it placed nothing on a
            # model of comparable length. They are still judged on raw bits and on the
            # curated cutoff; what is uncalibrated is one bar, not the call.
            "bits_per_pos_bar_not_comparable": (
                None if not t["calibrated"]
                else sum(1 for r in band if r[placed_key]
                         and r["bits_per_pos_bar_comparable"] is False)),
            "calibrated": t["calibrated"],
            "reading": t["reading"],
        })
    return out


def contig_band_census(rows: list[dict], contig_nt: dict[str, int]) -> list[dict]:
    """One row per contig-length band: the question as the floor is stated.

    THE DENOMINATOR IS EVERY CONTIG SCORED, not every contig that produced a gene. A
    contig whose longest open reading frame is under `--min-aa` was asked and answered
    nothing, and dropping it would report coverage over the contigs that answered -- the
    same inflation that read a false-call rate of 0.707 where the answer was 0.097 on this
    exact material. `contigs_with_a_gene` is therefore a column and not a filter.
    """
    by_band: dict[str, dict] = {}
    for label in band_order(NT_BAND_EDGES):
        by_band[label] = {"nt_band": label, "contigs_scored": 0, "contigs_with_a_gene": 0,
                          "contigs_with_a_calibrated_call": 0,
                          "contigs_with_a_raw_call": 0, "genes_asked": 0}
    genes_by_contig: dict[str, list[dict]] = collections.defaultdict(list)
    for r in rows:
        genes_by_contig[r["contig"]].append(r)
    for contig, nt in contig_nt.items():
        rec = by_band[band_label(int(nt), NT_BAND_EDGES)]
        rec["contigs_scored"] += 1
        genes = genes_by_contig.get(contig, [])
        rec["genes_asked"] += len(genes)
        if genes:
            rec["contigs_with_a_gene"] += 1
        if any(g["placed"] for g in genes):
            rec["contigs_with_a_raw_call"] += 1
        if any(g["placed_band_calibrated"] is True for g in genes):
            rec["contigs_with_a_calibrated_call"] += 1
    out = []
    for label in band_order(NT_BAND_EDGES):
        rec = by_band[label]
        n = rec["contigs_scored"]
        out.append({
            **rec,
            "contigs_still_unknown": n - rec["contigs_with_a_calibrated_call"],
            "calibrated_call_share": (round(rec["contigs_with_a_calibrated_call"] / n, 4)
                                      if n else None),
            "raw_call_share": (round(rec["contigs_with_a_raw_call"] / n, 4)
                               if n else None),
        })
    return out


# ----------------------------------------------------------------------------- the arms


def shuffle_arm_counting_refusals(contigs: dict[str, str], rng: random.Random,
                                  replicates: int = 1) -> dict:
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

    WHY REPLICATES, AND WHAT THEY COST. A dinucleotide shuffle destroys long open reading
    frames -- all three stop codons are AT-rich and a shuffled 3 kb contig rarely keeps a
    400-residue frame -- so one shuffle per contig yields a null whose genes are piled at
    the short end. On this pile that leaves the long bands with too few null genes to set
    a bar, which is the one place the stage already has a published number to compare
    against. More passes over the same contigs deepen the null where it is thin.

    The cost is a bias that has to be stated rather than removed: the bar is the null's
    MAXIMUM, and a maximum rises with the number of draws. A deeper null therefore sets a
    stricter bar, so a band with many null genes has its calibrated share biased DOWN
    relative to a band with few -- and replicates make that unevenness worse in the bands
    they help. `null_genes` is in every band's row for that reason and the direction is in
    the manifest; there is no control that removes it, and a reader comparing two bands
    has to read their null counts first.
    """
    out, refused = {}, []
    for rep in range(1, replicates + 1):
        for name, seq in contigs.items():
            try:
                one = shuffle_control.shuffle_arm({name: seq}, rng, kind="dinuc")
            except shuffle_control.ShuffleFailed as exc:
                refused.append({"contig": name, "nt": len(seq), "replicate": rep,
                                "why": str(exc)[:160]})
                continue
            # THE REPLICATE IS IN THE NAME, because the ORF caller names genes after their
            # contig and two replicates of one contig would otherwise collide in the
            # query dictionary -- which would silently halve the null instead of doubling
            # it, in the direction that makes every bar looser.
            suffix = "" if replicates == 1 else f"__r{rep}"
            out.update({k + suffix: v for k, v in one["shuffled"].items()})
    # REFUSALS BY CONTIG-LENGTH BAND, because they are not spread evenly and the bands
    # they concentrate in are the ones the lower floor added. A dead-ended Eulerian walk
    # is likelier on a short, low-complexity contig, so a refusal census given only as a
    # total hides a null that is both thinner AND drawn from different sequence in the
    # short bands than the real arm it calibrates. There is no control that removes this;
    # the direction is that a short band's null under-represents the repetitive contigs,
    # which are the ones that throw chance alignments, so the bar there is biased LOW and
    # the calibrated share biased up.
    refused_by_band: dict[str, int] = collections.Counter()
    offered_by_band: dict[str, int] = collections.Counter()
    for name, seq in contigs.items():
        offered_by_band[band_label(len(seq), NT_BAND_EDGES)] += replicates
    for r in refused:
        refused_by_band[band_label(int(r["nt"]), NT_BAND_EDGES)] += 1
    return {
        "shuffled": out,
        "replicates": replicates,
        "offered": len(contigs) * replicates,
        "refused_by_contig_length_band": {
            label: {"offered": offered_by_band.get(label, 0),
                    "refused": refused_by_band.get(label, 0),
                    "refusal_rate": (round(refused_by_band.get(label, 0)
                                           / offered_by_band[label], 4)
                                     if offered_by_band.get(label) else None)}
            for label in band_order(NT_BAND_EDGES)},
        "shuffled_count": len(out),
        "refused_by_the_walk": len(refused),
        "refused_examples": refused[:10],
        # OVER THE OFFER, which is the pile times the replicates. Reading it against
        # `len(contigs)` made this field negative the moment replicates were added, and a
        # negative count of dropped sequences is the kind of thing that discredits every
        # number beside it.
        "dropped_identical": len(contigs) * replicates - len(out) - len(refused),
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
    ap.add_argument("--null-replicates", type=int, default=1,
                    help="how many times each contig is shuffled. More than one deepens "
                         "the null where a dinucleotide shuffle leaves it thin, which is "
                         "the long gene-length bands; it also raises those bands' bars, "
                         "because the bar is a maximum. Recorded, not corrected.")
    ap.add_argument("--min-null-per-band", type=int, default=MIN_NULL_PER_BAND,
                    help="the fewest shuffled genes a gene-length band's bar may be read "
                         "from. A band below it is reported UNCALIBRATED and its calls "
                         "are counted nowhere, rather than being waved through against a "
                         "pile-wide bar the short bands were never calibrated for.")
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
    ap.add_argument("--null-table", type=Path,
                    help="the SHUFFLED arm's own per-gene table. Written by default "
                         "beside --out, because the band bars are read from these rows "
                         "and a bar nobody can recompute is a threshold without "
                         "provenance. It also carries the shuffle replicate in each "
                         "gene's name, which is what makes the bar's spread across "
                         "replicates readable from the committed files.")
    args = ap.parse_args()
    args.work.mkdir(parents=True, exist_ok=True)
    args.out.parent.mkdir(parents=True, exist_ok=True)
    table = args.table or args.out.parent / f"family_calls_s{args.seed}.tsv"
    null_table = args.null_table or args.out.parent / f"null_calls_s{args.seed}.tsv"

    for label, path in (("--pfam", args.pfam), ("--viral-proteins", args.viral_proteins)):
        if not Path(path).exists():
            raise FamilySortError(
                f"{label} {path} does not exist. Refusing to run one arm and report the "
                f"other: an arm that did not run and an arm that found nothing look "
                f"identical in the output, and that distinction has cost a claim here.")

    t_start = time.time()
    # THE REFERENCES ARE HASHED BEFORE ANYTHING IS SEARCHED AND AGAIN AFTER, AND A CHANGE
    # IS FATAL. This is CLAUDE.md's script-hash rule one layer out, and it is here because
    # the failure happened: a background fetcher finished mid-run and replaced
    # `Pfam-A.hmm` with a different assembly of the same 53,275 families while this stage
    # was searching it. Each arm opens the atlas afresh -- two operating points times three
    # arms is six opens -- so the real arm and the null it is calibrated against had read
    # different atlases, and the manifest, which hashes at the end, stamped the final
    # file's identity onto all six. A null and a measurement from different references are
    # two instruments, and their disagreement cannot be read.
    #
    # Hashing twice is the cheap check that makes that impossible to publish rather than
    # merely unlikely: ~4 s over 3.6 GB against an hour of search. It raises rather than
    # warning, because the output of such a run is indistinguishable from a clean one.
    refs_at_start = {"pfam": sha16(args.pfam),
                     "viral_proteins": sha16(args.viral_proteins)}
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
    shuffled = shuffle_arm_counting_refusals(contigs, rng, args.null_replicates)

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

    refs_at_end = {"pfam": sha16(args.pfam),
                   "viral_proteins": sha16(args.viral_proteins)}
    changed = {k: (refs_at_start[k], refs_at_end[k]) for k in refs_at_start
               if refs_at_start[k] != refs_at_end[k]}
    if changed:
        raise FamilySortError(
            "a reference changed while this stage was searching it: "
            + "; ".join(f"{k} was {a} and is now {b}" for k, (a, b) in changed.items())
            + ". Every arm opens the references afresh, so the arms have searched "
              "different data and the null no longer calibrates the measurement. "
              "Refusing to write a manifest, because an output from this run is "
              "indistinguishable from a clean one. Point --pfam and --viral-proteins at "
              "files nothing else writes, and run again."
        )

    rows = arms["real"]["orfs"]
    # THE BAND CALIBRATION, which has to happen after both arms and before the table: the
    # bar comes from the shuffled arm's genes in the same band, so neither arm can be
    # written out until both have run. A shuffled arm that produced too few genes in a
    # band leaves that band uncalibrated and says so, rather than borrowing another
    # band's bar.
    thresholds = band_thresholds(arms["shuffled"]["orfs"], args.report_at,
                                 args.min_null_per_band)
    apply_band_calibration(rows, thresholds, args.report_at)
    apply_band_calibration(arms["shuffled"]["orfs"], thresholds, args.report_at)
    bands = band_census(rows, thresholds, args.report_at)
    contig_bands = contig_band_census(rows, {k: len(v) for k, v in contigs.items()})
    write_table(rows, table)
    write_table(arms["shuffled"]["orfs"], null_table)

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
            "null_replicates": args.null_replicates,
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
            "sha256_16": refs_at_end["pfam"],
            "sha256_16_at_start": refs_at_start["pfam"],
            "unchanged_across_the_run": True,
            "header": hmm_text_head,
            "models_searched": arms["real"].get("models_searched"),
            "engine": f"pyhmmer=={__import__('pyhmmer').__version__}",
            "why_size_matters": ("'hits no family' always means 'no family in this "
                                 "atlas', so the atlas identity belongs in the manifest "
                                 "rather than in a reader's assumption."),
        },
        "pairwise_reference": {
            "path": provenance.rel(args.viral_proteins),
            "sha256_16": refs_at_end["viral_proteins"],
            "sha256_16_at_start": refs_at_start["viral_proteins"],
            "unchanged_across_the_run": True,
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
                "replicates": shuffled["replicates"],
                "shuffled": shuffled["shuffled_count"],
                "why_replicates": ("a dinucleotide shuffle rarely keeps a long open "
                                   "reading frame, so one pass leaves the long bands "
                                   "with too thin a null to set a bar. Deeper is also "
                                   "stricter, because the bar is a maximum: the bias is "
                                   "DOWN on the calibrated share in the bands with the "
                                   "most null genes, and `null_genes` is in every band's "
                                   "row so it can be read."),
                "dropped_identical": shuffled["dropped_identical"],
                "refused_by_the_walk": shuffled["refused_by_the_walk"],
                "refused_by_contig_length_band":
                    shuffled["refused_by_contig_length_band"],
                "why_by_band": ("a refusal is likelier on a short low-complexity contig, "
                                "so a total hides a null that is thinner and drawn from "
                                "different sequence in exactly the bands a lower floor "
                                "adds. The direction is that those bands' nulls "
                                "under-represent repetitive contigs, which are what "
                                "throws a chance alignment, so their bars are biased LOW "
                                "and their calibrated shares biased up. No control "
                                "removes it."),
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
        "band_calibration": {
            "what_it_is": ("a separate null for every gene-length band, because placement "
                           "at a fixed cutoff is a strong function of query length and a "
                           "pile-wide null is calibrated by the long genes. A call counts "
                           "as band-calibrated only if it beats the loudest score the "
                           "shuffled arm reached among genes of the same length."),
            "aa_band_edges": list(AA_BAND_EDGES),
            "nt_band_edges": list(NT_BAND_EDGES),
            "min_null_per_band": args.min_null_per_band,
            "read_at": args.report_at,
            "bars": thresholds,
            "by_gene_length": bands,
            "by_contig_length": contig_bands,
            "model_length_factor": MODEL_LENGTH_FACTOR,
            "two_readings": ("the bits-per-position bar is a maximum over a ratio, so a "
                             "band-wide one is set by the shortest model the null hit and "
                             "withdraws calls it is not comparable to. The reported "
                             "reading matches model length within "
                             f"{MODEL_LENGTH_FACTOR}x and declines where the null offers "
                             "no comparable placement; `*_band_wide` is the unmatched "
                             "reading, which is stricter, and both are given because the "
                             "matched one restores calls and so runs in the direction "
                             "that flatters this stage."),
            "calibrated_total": sum(1 for r in rows
                                    if r["placed_band_calibrated"] is True),
            "calibrated_total_band_wide": sum(
                1 for r in rows if r["placed_band_calibrated_band_wide"] is True),
            "failed_the_band_null": sum(1 for r in rows
                                        if r["placed_band_calibrated"] is False
                                        and (r["placed"] or r["relative_significant"])),
            "in_an_uncalibrated_band": sum(1 for r in rows
                                           if r["placed_band_calibrated"] is None),
            "reading": ("`failed_the_band_null` is a raw placement withdrawn by its own "
                        "band's control, and `in_an_uncalibrated_band` is a gene whose "
                        "band had too thin a null to judge. Neither is counted as placed, "
                        "and they are not the same finding."),
        },
        "families": arms["real"]["families"],
        "null_table": {
            "path": provenance.rel(null_table),
            "rows": len(arms["shuffled"]["orfs"]),
            "why": ("the rows every band bar is read from. A bar is the maximum over "
                    "these, so without them it is a number a reader has to take on "
                    "trust; with them the bar is recomputable and so is its spread "
                    "across the shuffle replicates, whose names are in the `contig` "
                    "column as a `__r<n>` suffix."),
        },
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
                      "bands": bands, "contig_bands": contig_bands,
                      "shuffled": arms["shuffled"]["census"] if "census" in arms["shuffled"]
                      else arms["shuffled"],
                      "nonviral": (arms["nonviral"]["census"]
                                   if "census" in arms["nonviral"] else arms["nonviral"])},
                     indent=1, default=str))


if __name__ == "__main__":
    main()
