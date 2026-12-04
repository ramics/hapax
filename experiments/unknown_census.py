#!/usr/bin/env python3
"""What the contigs nothing has named actually are: how many distinct things, and how many
of them are the assembler's own joins rather than sequence.

WHY THIS EXISTS. `results/family_floor/` put all 11,491 unidentified contigs of
SRR34217566 in front of a curated family atlas and a named-relative search and placed
3,361 of them. The other 8,130 - 7,780 of them under the old 1,000 nt floor - are reported
as one number, and a count of contigs is the wrong unit for them twice over:

  1. **A pile of contigs is not a pile of distinct unknowns.** An assembly of a wastewater
     library breaks one molecule into many pieces, and two pieces of the same molecule are
     one unknown wearing two names. Nothing in the cascade has ever compared the pile
     against itself, so the pile's own redundancy is unmeasured and every "N contigs
     unidentified" figure this repo has published is an upper bound on the number of
     distinct things in it by an unknown factor.

  2. **An assembler invents sequence that no database can name because it never existed.**
     A mis-join between two unrelated molecules is novel by construction: it is absent from
     every database for the same reason a new virus is, and it lands in exactly this pile.
     Longer contigs that are wrong are worse than short contigs that are right (CLAUDE.md),
     and the pile is the one place in this tool where that rule has never been applied.

SO THIS SCRIPT ANSWERS THREE QUESTIONS AND REFUSES THE FOURTH.

  * How many distinct unknowns, at nucleotide and at protein level, with the pile's own
    redundancy measured against the redundancy of the *identified* contigs of the same
    assembly - the known-positive comparator, because an assembly is redundant whatever
    is in it, and a redundancy figure without that comparator says nothing.
  * Are they genes or noise - pyrodigal's own coding score on the pile's ORFs against the
    score it reaches on dinucleotide-shuffled copies of the same contigs, per length band,
    because the pile is short and a short ORF is cheap to find in anything.
  * Which of them are joins - a de novo parent test (below), with a sensitivity arm of
    constructed joins, a false-flag arm of intact named contigs, and a noise arm of
    shuffled contigs, so the field's own error rate ships beside its rate.
  * It does NOT score novelty. Every arm here is a comparison against sequence that is
    already in hand, and a search cannot answer "is this new" (SPEC s1.1). What it can do
    is take things OUT of the pile, which is the only direction this tool's searches run.

THE PARENT TEST, AND WHAT IT CAN AND CANNOT SEE. The read-level chimaera flags this repo
already has are both measured to be uninformative here: ORF-subject disagreement fires on
46.3% of divergent contigs against 39.3% of a near-reference control
(`results/divergent_contigs/`), and the split-mapping call fires on 0.04% of unidentifiable
against 0.15% of identified contigs, the wrong way round (`results/partial_alignment/`).
Both ask whether the halves of a contig point at different *references*, which at this
distance is what a real divergent virus does too.

This asks a different question, and it needs no reference at all: **does each half of this
contig occur, nearly base for base, inside a DIFFERENT contig of this same assembly, while
the contig as a whole occurs in neither?** That is the UCHIME shape, with the assembly
standing in for the reference set. A genuine molecule's halves either occur nowhere else or
occur together in one place. A mis-join's halves occur apart, in the two contigs that
assembled the parent molecules correctly.

Its bound is the direct consequence of that: it sees a join only when BOTH parents also
assembled separately and survived into the committed assembly. A join whose parents did not
assemble is invisible to it, so **every rate it reports is a floor on the join rate, never
an estimate of it**, and the sensitivity arm measures sensitivity on the detectable class
only - it is a check that the test fires, not an estimate of how much it misses. Exact
k-mers also see identity and not homology (about 2% divergence at k=21 over a 190 nt half),
so a join between two diverged copies of the same family reads as one parent, not two.

NOTHING HERE IS SUBTRACTED FROM THE PILE ON A FLAG. A flagged contig is reported as
flagged and carried, because the field's false-flag rate on named sequence is a measured
number in this script's own output and it is not zero.
"""
from __future__ import annotations

import argparse
import collections
import csv
import gzip
import json
import math
import random
import statistics
import sys
import time
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))

import provenance
from shuffle_control import ShuffleFailed, shuffle_arm

K = 21
CODE = np.full(256, 255, dtype=np.uint8)
for i, b in enumerate("ACGT"):
    CODE[ord(b)] = i
    CODE[ord(b.lower())] = i
COMP = {0: 3, 1: 2, 2: 1, 3: 0}


# --------------------------------------------------------------------------- k-mers

def canonical_kmers(seq: str, k: int = K) -> np.ndarray:
    """Canonical 2-bit-packed k-mers of one sequence, as uint64, in sequence order.

    Canonical (the smaller of a k-mer and its reverse complement) because an assembler
    emits a contig in whichever orientation it happened to build, so two pieces of one
    molecule can be each other's reverse complement and a strand-aware comparison would
    call them unrelated.

    A window containing any non-ACGT base is dropped rather than mapped to a base, because
    mapping N to A manufactures a match. Dropped windows are not padded, so a caller that
    needs the count uses the length of what comes back, never len(seq) - k + 1.
    """
    a = CODE[np.frombuffer(seq.encode(), dtype=np.uint8)]
    n = a.size
    if n < k:
        return np.empty(0, dtype=np.uint64)
    ok = a != 255
    view = np.lib.stride_tricks.sliding_window_view(a, k)
    good = np.lib.stride_tricks.sliding_window_view(ok, k).all(axis=1)
    pw = (4 ** np.arange(k - 1, -1, -1, dtype=np.uint64))
    fwd = (view.astype(np.uint64) * pw).sum(axis=1)
    rc_a = np.where(ok, 3 - a, 255)[::-1]
    rview = np.lib.stride_tricks.sliding_window_view(rc_a, k)
    rev = (rview.astype(np.uint64) * pw).sum(axis=1)[::-1]
    return np.minimum(fwd, rev)[good]


class KmerTable:
    """Every canonical k-mer of a contig set, sorted, with the contig each came from.

    A dict of k-mer -> owners will not hold an assembly in this container; a sorted uint64
    array plus a parallel owner array will, and the lookup is two vectorised searchsorted
    calls plus one gather. The gather is built with the repeat/arange trick rather than a
    Python loop over ranges because the loop is minutes of interpreter time per arm.
    """

    def __init__(self, seqs: dict[str, str], k: int = K):
        self.k = k
        self.names = list(seqs)
        self.index = {n: i for i, n in enumerate(self.names)}
        kms, own = [], []
        for i, n in enumerate(self.names):
            v = canonical_kmers(seqs[n], k)
            kms.append(v)
            own.append(np.full(v.size, i, dtype=np.int32))
        allk = np.concatenate(kms) if kms else np.empty(0, dtype=np.uint64)
        allo = np.concatenate(own) if own else np.empty(0, dtype=np.int32)
        order = np.argsort(allk, kind="stable")
        self.kmers = allk[order]
        self.owners = allo[order]

    def owners_of(self, query: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
        """(owner id per occurrence, number of query k-mers that hit anything)."""
        if query.size == 0:
            return np.empty(0, dtype=np.int32), 0
        lo = np.searchsorted(self.kmers, query, side="left")
        hi = np.searchsorted(self.kmers, query, side="right")
        counts = (hi - lo).astype(np.int64)
        total = int(counts.sum())
        if total == 0:
            return np.empty(0, dtype=np.int32), 0
        starts = np.cumsum(counts) - counts
        idx = np.repeat(lo.astype(np.int64), counts) + (
            np.arange(total) - np.repeat(starts, counts))
        return self.owners[idx], int((counts > 0).sum())

    def best_parent(self, query: np.ndarray, exclude: set[int]) -> tuple[int, float]:
        """The contig holding the largest share of these k-mers, and that share.

        Share is of the query's k-mers, each counted once however often the parent carries
        it: a tandem repeat in the parent would otherwise push a share above 1.
        """
        if query.size == 0:
            return -1, 0.0
        # Counted over DISTINCT query k-mers, so a tandem repeat in the parent cannot
        # push a share above 1 and a repeat in the query cannot vote twice.
        uq = np.unique(query)
        lo = np.searchsorted(self.kmers, uq, side="left")
        hi = np.searchsorted(self.kmers, uq, side="right")
        counts = (hi - lo).astype(np.int64)
        total = int(counts.sum())
        starts = np.cumsum(counts) - counts
        idx = np.repeat(lo.astype(np.int64), counts) + (
            np.arange(total) - np.repeat(starts, counts))
        own = self.owners[idx]
        if own.size == 0:
            return -1, 0.0
        tally = collections.Counter(own.tolist())
        for e in exclude:
            tally.pop(e, None)
        if not tally:
            return -1, 0.0
        best, n = tally.most_common(1)[0]
        return int(best), n / float(uq.size)


# --------------------------------------------------------------------------- io

def read_fasta(path: Path) -> dict[str, str]:
    op = gzip.open if str(path).endswith(".gz") else open
    seqs, name, buf = {}, None, []
    with op(path, "rt") as fh:
        for line in fh:
            if line.startswith(">"):
                if name is not None:
                    seqs[name] = "".join(buf)
                name, buf = line[1:].strip().split()[0], []
            else:
                buf.append(line.strip())
    if name is not None:
        seqs[name] = "".join(buf)
    return seqs


def contig_length(name: str) -> int:
    return int(name.split("_length_")[1].split("_")[0])


def contig_cov(name: str) -> float:
    return float(name.split("_cov_")[1].split("_")[0])


def unknown_names(pile: Path, calls: Path) -> tuple[list[str], dict]:
    """The pile contigs with no calibrated family call, read from committed files.

    `placed_band_calibrated` is the column `results/family_floor/` reports its headline
    from - a raw placement that beat its own gene-length band's shuffled null. The
    band-wide reading of the same bar is a second column there; this script takes the
    matched one, which is the one that run's headline is stated in, and records which.
    """
    names = [l.strip() for l in open(pile) if l.strip()]
    placed, asked = set(), set()
    with open(calls) as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            asked.add(row["contig"])
            if row["placed_band_calibrated"] == "True":
                placed.add(row["contig"])
    unknown = [n for n in names if n not in placed]
    census = {"pile": len(names), "calibrated_placed_contigs": len(placed),
              "unknown": len(unknown),
              "unknown_below_1000nt": sum(1 for n in unknown if contig_length(n) < 1000),
              "unknown_with_a_gene_asked": sum(1 for n in unknown if n in asked),
              "placed_column": "placed_band_calibrated"}
    return unknown, census


# --------------------------------------------------------------------------- grouping

def group_by_containment(seqs: dict[str, str], thresholds: list[float]) -> dict:
    """Group a contig set by shared exact k-mers, two linkage rules, several thresholds.

    TWO RULES BECAUSE ONE OF THEM COLLAPSES. Connected components join A to C whenever a
    B exists that is close to both, and on sequence data that chains a whole pile into one
    group at a threshold where no pair in it is actually similar. A greedy centroid pass -
    longest contig first, absorb everything above the threshold, repeat on what is left -
    cannot chain. They answer different questions: components say how many *molecules* the
    pile might be covering, centroids say how many *distinct sequences* it holds. Both
    ship, with the gap between them as the readout of how much chaining there is.

    Reported at several thresholds because a single one is a choice and this is a census.
    """
    names = sorted(seqs, key=lambda n: -contig_length(n))
    kms = {n: np.unique(canonical_kmers(seqs[n])) for n in names}
    table = KmerTable(seqs)
    out = {}
    pairs = collections.defaultdict(dict)   # containment, both directions
    for n in names:
        q = kms[n]
        if q.size == 0:
            continue
        owners, _ = table.owners_of(q)
        if owners.size == 0:
            continue
        tally = collections.Counter(owners.tolist())
        me = table.index[n]
        tally.pop(me, None)
        for o, c in tally.items():
            other = table.names[o]
            smaller = min(q.size, max(kms[other].size, 1))
            pairs[n][other] = c / float(smaller)
    for t in thresholds:
        parent = {n: n for n in names}

        def find(x):
            while parent[x] != x:
                parent[x] = parent[parent[x]]
                x = parent[x]
            return x

        edges = 0
        for a, row in pairs.items():
            for b, c in row.items():
                if c >= t:
                    edges += 1
                    ra, rb = find(a), find(b)
                    if ra != rb:
                        parent[ra] = rb
        comp = collections.Counter(find(n) for n in names)
        # greedy centroid
        taken, centroids, members = set(), [], {}
        for n in names:
            if n in taken:
                continue
            centroids.append(n)
            taken.add(n)
            members[n] = 1
            for b, c in pairs.get(n, {}).items():
                if b not in taken and c >= t:
                    taken.add(b)
                    members[n] += 1
        out[f"{t:.2f}"] = {
            "edges": edges // 2 if edges else 0,
            "components": len(comp),
            "largest_component": max(comp.values()) if comp else 0,
            "contigs_in_a_multi_component": sum(v for v in comp.values() if v > 1),
            "centroid_clusters": len(centroids),
            "largest_centroid_cluster": max(members.values()) if members else 0,
            "contigs_absorbed_by_a_centroid": len(names) - len(centroids),
        }
    return {"contigs": len(names), "by_threshold": out}


# --------------------------------------------------------------------------- orfs

def call_orfs(seqs: dict[str, str], min_aa: int) -> list[dict]:
    """pyrodigal in meta mode, with the gene's own coding score kept.

    Meta mode and a 60-residue floor so these genes are the same genes
    `results/family_floor/` asked about; the score is kept because this script's question
    about them is whether they are genes at all, and that is pyrodigal's own statistic
    rather than anything downstream. `gene.score` is the dynamic-programming score of the
    call, which grows with length, so it is only ever read within a length band here.
    """
    import pyrodigal

    gf = pyrodigal.GeneFinder(meta=True)
    orfs = []
    for name, seq in seqs.items():
        for i, g in enumerate(gf.find_genes(seq.encode()), start=1):
            aa = g.translate().rstrip("*")
            if len(aa) < min_aa:
                continue
            orfs.append({"orf": f"{name}__orf{i}", "contig": name,
                         "start": int(g.begin), "end": int(g.end),
                         "strand": int(g.strand), "aa_len": len(aa),
                         "partial": bool(g.partial_begin or g.partial_end),
                         "score": float(g.score), "cscore": float(g.cscore),
                         "gc_cont": float(g.gc_cont), "aa": aa})
    return orfs


AA_BANDS = [(0, 100, "<=100"), (101, 150, "101-150"), (151, 250, "151-250"),
            (251, 400, "251-400"), (401, 10 ** 9, "401+")]


def aa_band(n: int) -> str:
    for lo, hi, label in AA_BANDS:
        if lo <= n <= hi:
            return label
    return "401+"


def coding_score_arm(real: list[dict], null: list[dict]) -> dict:
    """Does the pile's best gene score above anything the same contigs reach when shuffled?

    Per length band, because pyrodigal's score grows with length and the pile is short.

    THE BIAS, STATED. pyrodigal's score is a codon- and GC-model score, so it reads
    coding-like on real non-coding sequence of ordinary composition too: the direction is
    that a real untranslated region scores HIGHER than a shuffle of itself, and nothing
    here removes that. So a gene clearing its band's loudest shuffled score is evidence it
    is not a shuffle artefact, not evidence it is translated. The control that would
    remove it does not exist in this container (no ribosome profiling, no proteomics), and
    the number is reported with the direction alone, per CLAUDE.md.
    """
    nulls = collections.defaultdict(list)
    for o in null:
        nulls[aa_band(o["aa_len"])].append(o["score"])
    per_band, over = {}, 0
    for lo, hi, label in AA_BANDS:
        r = [o["score"] for o in real if aa_band(o["aa_len"]) == label]
        n = nulls.get(label, [])
        bar = max(n) if n else None
        clears = sum(1 for s in r if bar is not None and s > bar)
        over += clears
        per_band[label] = {
            "real_genes": len(r), "null_genes": len(n),
            "null_loudest_score": round(bar, 2) if bar is not None else None,
            "real_median_score": round(statistics.median(r), 2) if r else None,
            "null_median_score": round(statistics.median(n), 2) if n else None,
            "real_over_loudest_null": clears,
            "share": round(clears / len(r), 4) if r and bar is not None else None,
            "calibrated": bar is not None,
        }
    return {"genes": len(real), "null_genes": len(null),
            "genes_over_their_band_null": over, "by_band": per_band}


# --------------------------------------------------------------------------- protein groups

def phmmer_groups(orfs: list[dict], null_orfs: list[dict], threads: int,
                  evalue: float, group_table: Path | None = None,
                  link_table: Path | None = None) -> dict:
    """All-against-all protein search inside the pile, with the null run the same way.

    WHY A PROFILE SEARCH AND NOT k-MERS. The nucleotide pass above sees identity only;
    two pieces of the same protein family at 40% identity share no 21-mer and would be
    counted as two unknowns. phmmer builds a profile from each query, which is the most
    sensitive thing available here without a structure, and it is the same pyhmmer that
    the family sort runs so no new pin is introduced.

    THE BAR IS THE NULL'S LOUDEST LINK, NOT THE E-VALUE. An E-value from an all-against-all
    pass over 9,000 related queries is not the E-value its model assumes; the honest bar is
    the best score reached between two ORFs called from dinucleotide-shuffled copies of
    these same contigs, which is a link that cannot be homology. Both readings ship.
    """
    import pyhmmer

    alpha = pyhmmer.easel.Alphabet.amino()

    def digital(rows):
        return pyhmmer.easel.DigitalSequenceBlock(alpha, [
            pyhmmer.easel.TextSequence(name=o["orf"].encode(),
                                       sequence=o["aa"]).digitize(alpha) for o in rows])

    def nm(x):
        return x.decode() if isinstance(x, bytes) else str(x)

    def allpairs(rows):
        if len(rows) < 2:
            return [], 0.0
        t0 = time.time()
        block = digital(rows)
        links = []
        for hits in pyhmmer.hmmer.phmmer(block, block, cpus=threads, E=10.0):
            q = nm(hits.query.name)
            for h in hits:
                t = nm(h.name)
                if t == q:
                    continue
                links.append((q, t, float(h.score), float(h.evalue)))
        return links, time.time() - t0

    null_links, null_s = allpairs(null_orfs)
    real_links, real_s = allpairs(orfs)
    null_bar = max((s for _, _, s, _ in null_links), default=0.0)

    def components(links, bits_bar, e_bar):
        parent = {}

        def find(x):
            parent.setdefault(x, x)
            while parent[x] != x:
                parent[x] = parent[parent[x]]
                x = parent[x]
            return x

        n = 0
        for q, t, s, e in links:
            if s <= bits_bar or e >= e_bar:
                continue
            n += 1
            ra, rb = find(q), find(t)
            if ra != rb:
                parent[ra] = rb
        groups = collections.Counter(find(x) for x in parent)
        return {"links_kept": n, "orfs_in_a_group": len(parent),
                "groups": len(groups),
                "largest_group": max(groups.values()) if groups else 0,
                "group_size_top10": sorted(groups.values(), reverse=True)[:10]}

    by_orf = {o["orf"]: o for o in orfs}
    kept = [(q, t, s, e) for q, t, s, e in real_links if s > null_bar and e < evalue]
    contig_links = {(by_orf[q]["contig"], by_orf[t]["contig"])
                    for q, t, _, _ in kept if q in by_orf and t in by_orf}

    # Group membership is written out rather than only counted: the next stage picks its
    # subjects as "one per recurring group plus the longest genes", and a group it cannot
    # read the membership of is a group it cannot sample.
    parent: dict[str, str] = {}

    def find(x):
        parent.setdefault(x, x)
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x

    for q, t, _, _ in kept:
        ra, rb = find(q), find(t)
        if ra != rb:
            parent[ra] = rb
    groups = collections.defaultdict(list)
    for o in orfs:
        groups[find(o["orf"]) if o["orf"] in parent else o["orf"]].append(o["orf"])
    sizes = {g: len(v) for g, v in groups.items()}
    ids = {g: i + 1 for i, (g, _) in
           enumerate(sorted(sizes.items(), key=lambda kv: (-kv[1], kv[0])))}
    if group_table is not None:
        group_table.parent.mkdir(parents=True, exist_ok=True)
        with open(group_table, "w", newline="") as fh:
            w = csv.writer(fh, delimiter="\t")
            w.writerow(["orf", "contig", "aa_len", "group_id", "group_size"])
            for g, members in groups.items():
                for m in sorted(members):
                    w.writerow([m, by_orf[m]["contig"], by_orf[m]["aa_len"],
                                ids[g], sizes[g]])
    if link_table is not None:
        with open(link_table, "w", newline="") as fh:
            w = csv.writer(fh, delimiter="\t")
            w.writerow(["query_orf", "target_orf", "bits", "evalue", "arm"])
            for q, t, s, e in kept:
                w.writerow([q, t, round(s, 2), f"{e:.3g}", "pile"])
            for q, t, s, e in null_links:
                w.writerow([q, t, round(s, 2), f"{e:.3g}", "dinuc_shuffled"])

    # the same single-linkage walk at contig level, which is the product's unit
    cparent: dict[str, str] = {}

    def cfind(x):
        cparent.setdefault(x, x)
        while cparent[x] != x:
            cparent[x] = cparent[cparent[x]]
            x = cparent[x]
        return x

    for a, b in contig_links:
        if a == b:
            continue
        ra, rb = cfind(a), cfind(b)
        if ra != rb:
            cparent[ra] = rb
    contigs_all = {o["contig"] for o in orfs}
    ccomp = collections.Counter(cfind(c) for c in contigs_all)
    return {
        "group_sizes_top20": sorted(sizes.values(), reverse=True)[:20],
        "distinct_protein_groups_including_singletons": len(sizes),
        "contigs_with_a_gene": len(contigs_all),
        "contig_groups_from_protein_links": len(ccomp),
        "largest_contig_group": max(ccomp.values()) if ccomp else 0,
        "contigs_in_a_multi_contig_group": sum(v for v in ccomp.values() if v > 1),
        "orfs": len(orfs), "null_orfs": len(null_orfs),
        "seconds_real": round(real_s, 1), "seconds_null": round(null_s, 1),
        "null_links_at_E10": len(null_links),
        "null_loudest_link_bits": round(null_bar, 2),
        "evalue_bar": evalue,
        "at_evalue_bar_only": components(real_links, 0.0, evalue),
        "at_null_bar_and_evalue": components(kept, 0.0, 10.0),
        "null_arm_at_its_own_evalue_bar": components(null_links, 0.0, evalue),
        "distinct_contig_pairs_linked": len(
            {tuple(sorted(p)) for p in contig_links if p[0] != p[1]}),
    }


# --------------------------------------------------------------------------- chimaera

def junction_fields(seq: str) -> dict:
    """Composition and repeat readouts around the midpoint, the join-free evidence.

    Tetranucleotide frequency distance between the halves is the classic compositional
    chimaera cue; a real genome has internal composition variation too, which is why its
    operating point here is set on INTACT NAMED contigs and its sensitivity read on
    constructed joins, rather than chosen.
    """
    h = len(seq) // 2
    left, right = seq[:h], seq[h:]

    def tetra(s):
        c = collections.Counter(s[i:i + 4] for i in range(len(s) - 3))
        c = {k: v for k, v in c.items() if set(k) <= set("ACGT")}
        tot = sum(c.values()) or 1
        return c, tot

    cl, tl = tetra(left)
    cr, tr = tetra(right)
    keys = set(cl) | set(cr)
    d = math.sqrt(sum((cl.get(k, 0) / tl - cr.get(k, 0) / tr) ** 2 for k in keys))

    def gc(s):
        n = sum(1 for b in s if b in "GCgc")
        return n / len(s) if s else 0.0

    k16 = collections.Counter(seq[i:i + 16] for i in range(len(seq) - 15))
    dup = sum(c for c in k16.values() if c > 1)
    tot16 = sum(k16.values()) or 1
    best_period, best_score = 0, 0.0
    for p in range(1, 13):
        if len(seq) <= p:
            continue
        match = sum(1 for a, b in zip(seq, seq[p:]) if a == b)
        s = match / (len(seq) - p)
        if s > best_score:
            best_score, best_period = s, p
    return {"tetra_half_distance": round(d, 5),
            "gc_step": round(abs(gc(left) - gc(right)), 4),
            "kmer16_duplicate_frac": round(dup / tot16, 4),
            "tandem_period": best_period, "tandem_identity": round(best_score, 4)}


def parent_test(queries: dict[str, str], table: KmerTable, seqs_by_name: dict[str, str],
                half_cov: float, whole_cov: float, min_nt: int,
                min_side_kmers: int = 40, candidates: int = 6) -> list[dict]:
    """One row per query: the best two-parent explanation of it, over all breakpoints.

    WHY THE BREAKPOINT IS SEARCHED AND NOT ASSUMED. The first version of this test split
    the query at its midpoint and asked for a parent per half. That reads a constructed
    join - whose junction sits wherever the two parents' lengths put it - as one half
    containing sequence from both parents, and it measured 36% sensitivity on joins it
    should have caught every one of. A chimaera's junction is not at the middle of
    anything, so the breakpoint is a parameter of the test and has to be fitted per query,
    which is what UCHIME does and why it works.

    The fit: take the few contigs sharing most k-mers with the query, mark for each of
    them which of the query's k-mer positions it carries, and maximise, over every ordered
    pair of them and every breakpoint, the share of the query explained by the first
    before the break and the second after it. A flag needs both sides at `half_cov` or
    better over at least `min_side_kmers` positions, two DIFFERENT parents, and no single
    contig explaining `whole_cov` of the query on its own - that last clause is what keeps
    a contig that is simply a piece of a longer one from being called a join.
    """
    rows = []
    member_cache: dict[int, np.ndarray] = {}

    def member(owner: int) -> np.ndarray:
        if owner not in member_cache:
            member_cache[owner] = np.unique(
                canonical_kmers(seqs_by_name[table.names[owner]]))
        return member_cache[owner]

    for name, seq in queries.items():
        if len(seq) < min_nt:
            rows.append({"query": name, "tested": False, "reason": "shorter than min_nt"})
            continue
        me = {table.index[name]} if name in table.index else set()
        q = canonical_kmers(seq)                     # in sequence order, duplicates kept
        n = q.size
        if n < 2 * min_side_kmers:
            rows.append({"query": name, "tested": False,
                         "reason": "too few scorable k-mers"})
            continue
        owners, _ = table.owners_of(np.unique(q))
        tally = collections.Counter(owners.tolist())
        for e in me:
            tally.pop(e, None)
        top = [o for o, _ in tally.most_common(candidates)]
        wp, wc = (top[0], 0.0) if top else (-1, 0.0)
        best = {"cov": 0.0, "pair": None, "break": None, "left": 0.0, "right": 0.0}
        present = {}
        for o in top:
            p = np.isin(q, member(o))
            present[o] = np.concatenate([[0], np.cumsum(p)])
            cov = present[o][-1] / float(n)
            if cov > wc:
                wp, wc = o, cov
        for a in top:
            for b in top:
                if a == b:
                    continue
                ca, cb = present[a], present[b]
                bps = np.arange(min_side_kmers, n - min_side_kmers + 1)
                if bps.size == 0:
                    continue
                left = ca[bps] / bps
                right = (cb[n] - cb[bps]) / (n - bps)
                joint = (ca[bps] + cb[n] - cb[bps]) / float(n)
                i = int(np.argmax(np.minimum(left, right)))
                if min(left[i], right[i]) > min(best["left"], best["right"]):
                    best = {"cov": float(joint[i]), "pair": (a, b),
                            "break": int(bps[i]), "left": float(left[i]),
                            "right": float(right[i])}
        flag = (best["pair"] is not None and best["left"] >= half_cov
                and best["right"] >= half_cov and wc < whole_cov)
        pa, pb = best["pair"] if best["pair"] else (-1, -1)
        row = {"query": name, "tested": True, "query_kmers": int(n),
               "left_parent": table.names[pa] if pa >= 0 else None,
               "left_cov": round(best["left"], 4),
               "right_parent": table.names[pb] if pb >= 0 else None,
               "right_cov": round(best["right"], 4),
               "breakpoint_kmer": best["break"],
               "whole_parent": table.names[wp] if wp >= 0 else None,
               "whole_cov": round(wc, 4),
               "join_flag": bool(flag)}
        row.update(junction_fields(seq))
        rows.append(row)
    return rows


def constructed_joins(named: dict[str, str], rng: random.Random, n: int,
                      min_nt: int) -> dict[str, str]:
    """Joins built from the left half of one named contig and the right half of another.

    The sensitivity arm. Both parents stay in the reference table, which is exactly the
    case the test can see, so this measures whether the test FIRES, and not what share of
    real joins it would catch - a real join whose parents did not assemble separately is
    invisible to it and is not represented here. Stated in the manifest beside the rate.
    """
    pool = [n_ for n_, s in named.items() if len(s) >= min_nt]
    rng.shuffle(pool)
    out = {}
    for i in range(0, min(len(pool) - 1, 2 * n), 2):
        a, b = pool[i], pool[i + 1]
        sa, sb = named[a], named[b]
        seq = sa[:len(sa) // 2] + sb[len(sb) // 2:]
        out[f"constructed_{a}__PLUS__{b}"] = seq
        if len(out) >= n:
            break
    return out


# --------------------------------------------------------------------------- main

def flag_rate(rows: list[dict]) -> dict:
    tested = [r for r in rows if r.get("tested")]
    flagged = [r for r in tested if r["join_flag"]]
    return {"offered": len(rows), "tested": len(tested), "flagged": len(flagged),
            "rate": round(len(flagged) / len(tested), 4) if tested else None}


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--contigs", type=Path, required=True)
    ap.add_argument("--pile", type=Path, required=True)
    ap.add_argument("--calls", type=Path, required=True)
    ap.add_argument("--seed", type=int, required=True)
    ap.add_argument("--threads", type=int, default=4)
    ap.add_argument("--min-aa", type=int, default=60)
    ap.add_argument("--evalue", type=float, default=1e-3)
    ap.add_argument("--parent-half-cov", type=float, default=0.90)
    ap.add_argument("--parent-whole-cov", type=float, default=0.80)
    ap.add_argument("--parent-min-nt", type=int, default=300)
    ap.add_argument("--comparator-n", type=int, default=2000,
                    help="named contigs sampled for the false-flag and redundancy arms")
    ap.add_argument("--constructed-n", type=int, default=500)
    ap.add_argument("--containment", type=float, nargs="+",
                    default=[0.30, 0.50, 0.80, 0.95])
    ap.add_argument("--out", type=Path, required=True)
    ap.add_argument("--table", type=Path, required=True)
    ap.add_argument("--orf-table", type=Path, required=True)
    ap.add_argument("--group-table", type=Path, required=True,
                    help="orf -> protein group id, the next stage's sampling frame")
    ap.add_argument("--link-table", type=Path, required=True,
                    help="every kept protein link and every null link, so the groups "
                         "are recomputable without re-running the search")
    args = ap.parse_args()

    t_start = time.time()
    rng = random.Random(args.seed)
    timings = {}

    unknown, pile_census = unknown_names(args.pile, args.calls)
    unknown_set = set(unknown)
    t0 = time.time()
    all_contigs = read_fasta(args.contigs)
    timings["read_assembly_s"] = round(time.time() - t0, 1)
    missing = [n for n in unknown if n not in all_contigs]
    if missing:
        raise SystemExit(f"{len(missing)} pile contigs are not in {args.contigs}; "
                         f"first is {missing[0]}")
    unk = {n: all_contigs[n] for n in unknown}
    placed_pile = {n: all_contigs[n] for n in
                   (set(l.strip() for l in open(args.pile) if l.strip()) - unknown_set)}
    named = {n: s for n, s in all_contigs.items()
             if n not in set(l.strip() for l in open(args.pile) if l.strip())}

    # The known-positive comparator: contigs the cascade DID name, sampled to the
    # unknown pile's own length distribution, because redundancy and every junction field
    # below is a function of length and an unmatched comparator would measure length.
    bands = collections.Counter()
    for n in unknown:
        bands[contig_length(n) // 100] += 1
    by_band = collections.defaultdict(list)
    for n in named:
        by_band[contig_length(n) // 100].append(n)
    for v in by_band.values():
        v.sort()
        rng.shuffle(v)
    want = max(1, args.comparator_n)
    scale = want / float(len(unknown))
    comparator = []
    for b, c in sorted(bands.items()):
        take = min(len(by_band[b]), int(round(c * scale)))
        comparator.extend(by_band[b][:take])
    comparator_seqs = {n: named[n] for n in comparator}

    # ---- the shuffled arm, imported and never reimplemented, over the contigs
    t0 = time.time()
    arm = shuffle_arm(unk, rng, kind="dinuc")
    shuffled = arm["shuffled"]
    timings["shuffle_s"] = round(time.time() - t0, 1)

    # ---- are they genes
    t0 = time.time()
    real_orfs = call_orfs(unk, args.min_aa)
    null_orfs = call_orfs(shuffled, args.min_aa)
    timings["orfs_s"] = round(time.time() - t0, 1)
    coding = coding_score_arm(real_orfs, null_orfs)

    # ---- how many distinct unknowns, nucleotide level
    t0 = time.time()
    nt_unknown = group_by_containment(unk, args.containment)
    nt_named = group_by_containment(comparator_seqs, args.containment)
    nt_shuffled = group_by_containment(shuffled, args.containment)
    timings["nucleotide_grouping_s"] = round(time.time() - t0, 1)

    # ---- how many distinct unknowns, protein level
    t0 = time.time()
    prot = phmmer_groups(real_orfs, null_orfs, args.threads, args.evalue,
                         group_table=args.group_table, link_table=args.link_table)
    timings["protein_grouping_s"] = round(time.time() - t0, 1)

    # ---- joins
    t0 = time.time()
    table = KmerTable(all_contigs)
    timings["assembly_kmer_table_s"] = round(time.time() - t0, 1)
    t0 = time.time()
    rows_unknown = parent_test(unk, table, all_contigs, args.parent_half_cov,
                               args.parent_whole_cov, args.parent_min_nt)
    rows_named = parent_test(comparator_seqs, table, all_contigs, args.parent_half_cov,
                             args.parent_whole_cov, args.parent_min_nt)
    joins = constructed_joins(named, rng, args.constructed_n, args.parent_min_nt)
    rows_joins = parent_test(joins, table, all_contigs, args.parent_half_cov,
                             args.parent_whole_cov, args.parent_min_nt)
    rows_shuf = parent_test(shuffled, table, all_contigs, args.parent_half_cov,
                            args.parent_whole_cov, args.parent_min_nt)
    timings["parent_test_s"] = round(time.time() - t0, 1)

    # the compositional channel, with its operating point set on named sequence
    def tetra_of(rows):
        return [r["tetra_half_distance"] for r in rows if r.get("tested")]

    named_tetra = sorted(tetra_of(rows_named))
    bar = named_tetra[int(0.95 * (len(named_tetra) - 1))] if named_tetra else None

    def over_bar(rows):
        v = tetra_of(rows)
        if bar is None or not v:
            return None
        return round(sum(1 for x in v if x > bar) / len(v), 4)

    composition = {
        "operating_point": "95th percentile of intact named contigs, matched to the "
                           "pile's length distribution",
        "tetra_half_distance_bar": round(bar, 5) if bar is not None else None,
        "named_intact_over_bar": over_bar(rows_named),
        "constructed_joins_over_bar": over_bar(rows_joins),
        "unknown_pile_over_bar": over_bar(rows_unknown),
        "shuffled_over_bar": over_bar(rows_shuf),
        "median_tetra_half_distance": {
            "named_intact": round(statistics.median(tetra_of(rows_named)), 5)
            if tetra_of(rows_named) else None,
            "constructed_joins": round(statistics.median(tetra_of(rows_joins)), 5)
            if tetra_of(rows_joins) else None,
            "unknown_pile": round(statistics.median(tetra_of(rows_unknown)), 5)
            if tetra_of(rows_unknown) else None,
            "shuffled": round(statistics.median(tetra_of(rows_shuf)), 5)
            if tetra_of(rows_shuf) else None},
        "bias": "a real genome has internal composition variation, so this field reads "
                "high on intact sequence too; the bar is therefore fitted on intact named "
                "contigs at a 5% false-flag rate by construction and the only readable "
                "number is the constructed-join arm's rate above it",
    }

    # ---- the per-contig table
    flagged = {r["query"] for r in rows_unknown if r.get("tested") and r["join_flag"]}
    orfs_by_contig = collections.defaultdict(list)
    for o in real_orfs:
        orfs_by_contig[o["contig"]].append(o)
    kept_links = prot["at_null_bar_and_evalue"]
    args.table.parent.mkdir(parents=True, exist_ok=True)
    with open(args.table, "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(["contig", "length_nt", "coverage", "genes_over_60aa",
                    "longest_gene_aa", "best_gene_score", "gene_band",
                    "join_flag", "left_parent", "left_cov", "right_parent",
                    "right_cov", "whole_cov", "tetra_half_distance", "gc_step",
                    "kmer16_duplicate_frac", "tandem_period", "tandem_identity"])
        prow = {r["query"]: r for r in rows_unknown}
        for n in unknown:
            gs = orfs_by_contig.get(n, [])
            best = max(gs, key=lambda o: o["score"]) if gs else None
            r = prow.get(n, {})
            w.writerow([n, contig_length(n), contig_cov(n), len(gs),
                        max((o["aa_len"] for o in gs), default=0),
                        round(best["score"], 2) if best else "",
                        aa_band(best["aa_len"]) if best else "",
                        r.get("join_flag", ""), r.get("left_parent") or "",
                        r.get("left_cov", ""), r.get("right_parent") or "",
                        r.get("right_cov", ""), r.get("whole_cov", ""),
                        r.get("tetra_half_distance", ""), r.get("gc_step", ""),
                        r.get("kmer16_duplicate_frac", ""), r.get("tandem_period", ""),
                        r.get("tandem_identity", "")])

    with open(args.orf_table, "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(["orf", "contig", "aa_len", "band", "partial", "score", "cscore",
                    "gc_cont", "arm"])
        for o in real_orfs:
            w.writerow([o["orf"], o["contig"], o["aa_len"], aa_band(o["aa_len"]),
                        o["partial"], round(o["score"], 2), round(o["cscore"], 2),
                        round(o["gc_cont"], 4), "pile"])
        for o in null_orfs:
            w.writerow([o["orf"], o["contig"], o["aa_len"], aa_band(o["aa_len"]),
                        o["partial"], round(o["score"], 2), round(o["cscore"], 2),
                        round(o["gc_cont"], 4), "dinuc_shuffled"])

    manifest = {
        "what": "census of the unidentified contigs with no calibrated family call: how "
                "many distinct unknowns, whether they are genes, and which are joins",
        "scores_novelty": False,
        "seed": args.seed,
        "provenance": provenance.provenance(__file__),
        "inputs": {
            "contigs": provenance.rel(args.contigs),
            "pile": provenance.rel(args.pile),
            "calls": provenance.rel(args.calls)},
        "parameters": {k: (str(v) if isinstance(v, Path) else v)
                       for k, v in vars(args).items()},
        "pile_census": pile_census,
        "assembly": {"contigs": len(all_contigs),
                     "named_by_the_cascade": len(named),
                     "pile_with_a_calibrated_call": len(placed_pile),
                     "unknown": len(unk)},
        "comparator": {"what": "contigs the cascade named, sampled to the unknown pile's "
                               "length distribution in 100 nt bands",
                       "contigs": len(comparator_seqs),
                       "median_length_nt": statistics.median(
                           [contig_length(n) for n in comparator_seqs])
                       if comparator_seqs else None,
                       "unknown_median_length_nt": statistics.median(
                           [contig_length(n) for n in unknown])},
        "shuffle_census": arm["census"],
        "are_they_genes": coding,
        "distinct_unknowns_nucleotide": {
            "unknown_pile": nt_unknown,
            "named_comparator": nt_named,
            "dinuc_shuffled_pile": nt_shuffled,
            "note": "containment of the smaller contig's distinct canonical 21-mers; "
                    "exact k-mers see about 2% divergence, so this counts pieces of the "
                    "same molecule and not relatives"},
        "distinct_unknowns_protein": prot,
        "joins": {
            "test": "the best two-parent explanation of each query over every "
                    "breakpoint: two different assembly contigs, each covering >= "
                    "half_cov of its own side over >= min_side_kmers positions, while no "
                    "single contig covers >= whole_cov of the query",
            "bound": "sees a join only when both parents also assembled separately, so "
                     "every rate is a floor; the constructed arm measures that the test "
                     "fires on the detectable class, not what share of joins it catches",
            "unknown_pile": flag_rate(rows_unknown),
            "named_intact_false_flag": flag_rate(rows_named),
            "constructed_joins_sensitivity": flag_rate(rows_joins),
            "dinuc_shuffled": flag_rate(rows_shuf),
            "composition_channel": composition,
            "flagged_unknown_contigs": [r["query"] for r in rows_unknown
                                        if r.get("tested") and r["join_flag"]],
            "flagged_named_contigs": [r["query"] for r in rows_named
                                      if r.get("tested") and r["join_flag"]],
            "untested": {
                "unknown_pile": sorted(collections.Counter(
                    r.get("reason") for r in rows_unknown
                    if not r.get("tested")).items()),
                "named_intact": sorted(collections.Counter(
                    r.get("reason") for r in rows_named
                    if not r.get("tested")).items())}},
        "coverage": {
            "what": "the assembler's own cov field, which `results/divergent_contigs/` "
                    "measured to understate mapped-back depth about fourfold, so it is "
                    "comparable between arms and not an absolute depth",
            "unknown_median": statistics.median([contig_cov(n) for n in unknown]),
            "named_comparator_median": statistics.median(
                [contig_cov(n) for n in comparator_seqs]) if comparator_seqs else None,
            "unknown_at_cov_le_2": round(sum(
                1 for n in unknown if contig_cov(n) <= 2.0) / len(unknown), 4),
            "named_at_cov_le_2": round(sum(
                1 for n in comparator_seqs if contig_cov(n) <= 2.0)
                / len(comparator_seqs), 4) if comparator_seqs else None},
        "timings_s": timings,
        "total_seconds": round(time.time() - t_start, 1),
    }
    args.out.parent.mkdir(parents=True, exist_ok=True)
    args.out.write_text(json.dumps(manifest, indent=2, sort_keys=False) + "\n")
    print(json.dumps({k: manifest[k] for k in
                      ("pile_census", "assembly", "are_they_genes", "joins")},
                     indent=2)[:4000])


if __name__ == "__main__":
    main()
