"""Split this sample's own assembly into what can be identified and what cannot.

WHY THIS EXISTS - a correction, not an addition. The first cut of the cascade
(`experiments/subtract_known.py`) subtracted the sample's own assembly wholesale, and that
was the most efficient filter measured by a wide margin: 35 MB of contigs removed 83.6% of
pairs alone. But Imo's three-tier architecture (2026-11-20) makes clear that this is the
wrong subtrahend:

  1. remove everything we can assemble AND identify - or identify at all, assembled or not;
  2. check everything we can assemble but CANNOT identify, for novelty;
  3. check the residual reads for genuinely new biology.

Subtracting the assembly wholesale swallows tier 2 entirely: a novel virus abundant enough
to assemble would be deleted as background before anyone looked at it. So the subtrahend
has to be defined by IDENTIFICATION, not by assembly. This script does that split, and the
cascade is re-run against the identified part only, with the unidentified contigs routed
to tier 2 rather than into the bin.

HOW A CONTIG COUNTS AS IDENTIFIED. Two independent routes, because they fail differently
and a contig only needs one of them:

  - nucleotide: Kraken2 assigns it a taxon at the stated confidence. Cheap, and the only
    route that can place non-coding sequence such as rRNA;
  - protein: DIAMOND blastx finds a hit at or above the stated bitscore. Reaches further
    down the divergence axis, which is the whole reason the project kept a protein tier.

Both are swept rather than fixed, and the partition is written at the operating point so
the downstream cascade is reproducible. A contig is "unidentifiable" only in the sense of
"not identified by these indexes at these thresholds", which is the same one-sided
statement the rest of this work makes about absence; the sweep is how that limit is
reported rather than hidden.

The tier-2 population is also described here rather than just counted: length and SPAdes
k-mer coverage from the contig headers, because tier 2's own success measure is
sensitivity on contigs where existing classifiers actually operate, and this project
measured that boundary at ~500 nt and ~2x coverage (PR #5, the abundance sweep).
"""

from __future__ import annotations

import argparse
import hashlib
import json
import platform
import re
import statistics as st
import subprocess
import sys
import time
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))

import loud
import reference_classes
import viral_calls

from subtract_known import dir_bytes, git_sha, kraken2

ROOT = Path(__file__).resolve().parents[1]

# SPAdes contig names carry length and k-mer coverage: NODE_1_length_12710_cov_727.441011
HEADER = re.compile(r"length_(\d+)_cov_([0-9.]+)")


def read_fasta(path: Path):
    name, buf = None, []
    with open(path) as h:
        for line in h:
            if line.startswith(">"):
                if name:
                    yield name, "".join(buf)
                name, buf = line[1:].strip(), []
            else:
                buf.append(line.strip())
    if name:
        yield name, "".join(buf)


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--seed", type=int, default=1,
                    help="unused: the input is a fixed assembly, but the repo requires it")
    ap.add_argument("--contigs", type=Path, default=ROOT / "data/geo/sample_contigs.fa")
    ap.add_argument("--k2-db", type=Path, default=ROOT / "data/k2_pluspf16")
    ap.add_argument("--classify-bin", type=Path,
                    default=Path("/home/user/tools/k2pkg/root/share/kraken2-2.17.2/libexec/classify"))
    ap.add_argument("--dmnd", type=Path, nargs="+",
                    default=[ROOT / "data/prot/sprot.dmnd",
                             ROOT / "data/prot/uniref50_10pct.dmnd"])
    ap.add_argument("--diamond-bin", type=Path, default=Path("/home/user/tools/diamond"))
    ap.add_argument("--k2-confidence", type=float, nargs="+", default=[0.0, 0.05, 0.1, 0.2])
    ap.add_argument("--operating-confidence", type=float, default=0.1)
    ap.add_argument("--operating-bitscore", type=float, default=50.0)
    ap.add_argument("--silva-mmi", type=Path,
                    default=Path("/tmp/claude-0/wk/subtract/silva.mmi"),
                    help="minimap2 index of SILVA SSU+LSU built by subtract_known.py")
    ap.add_argument("--rrna-min-mlen", type=int, default=100,
                    help="matching bases against SILVA for a CONTIG to count as "
                         "ribosomal. Stricter than the read-level floor because a contig "
                         "is long: a 40 nt match inside a 3 kb contig is a shared motif, "
                         "not a ribosomal contig")
    ap.add_argument("--min-len", type=int, default=200,
                    help="contigs shorter than this are not routed to tier 2: no "
                         "classifier in the 2024 benchmark operates there, so calling "
                         "them unidentifiable would overstate the tier-2 population")
    ap.add_argument("--threads", type=int, default=4)
    ap.add_argument("--work", type=Path, default=Path("/tmp/claude-0/wk/contigs"))
    ap.add_argument("--out", type=Path, default=ROOT / "results/subtract_known")
    ap.add_argument("--preflight", action="store_true",
                    help="check every input, index and binary and exit, running nothing")
    args = ap.parse_args()

    # REFUSE TO START. Asking for an index is a statement that the number depends on it
    # (loud.py rule 1). This stage defines the unidentified pile that tiers 2 and 3 are
    # about, so an index it was asked for and did not open changes what "unidentified"
    # means while the label and the exit status stay the same -- which is what happened:
    # `results/prod_SRR34217566/run_s1/contig_identification.json` records
    # `protein_dbs: ["viral"]` from a run whose config declared viral AND Swiss-Prot.
    pre = loud.Preflight("classify_contigs.py")
    pre.file(args.contigs, "assembly to classify")
    pre.kraken2_db(args.k2_db)
    pre.exe(args.classify_bin, "Kraken2 classify binary")
    pre.exe(args.diamond_bin, "DIAMOND binary")
    pre.file(args.silva_mmi, "SILVA minimap2 index")
    pre.require(bool(args.dmnd),
                "--dmnd was given no protein index. It has no default here because the "
                "pile this stage writes is defined by what the protein tier could not "
                "name, so an unnamed index is an unreadable pile")
    for db in args.dmnd:
        pre.file(db, "DIAMOND protein index (declared on --dmnd)")
    # EVERY INDEX'S CLASS IS RESOLVED BEFORE ANY SEARCH RUNS, and an undeclared one is a
    # refusal here rather than a background assumption later. Checked in the preflight and
    # not at the point of use, because by then two hours of DIAMOND have already run and the
    # cheap answer - "add an entry" - arrives after the expensive part. The classes that
    # follow decide what this run REPORTS, so a run whose index nobody classed would still
    # subtract correctly and still report nothing, which is the failure being fixed.
    classed = {}
    for db in [*args.dmnd, args.k2_db, Path("silva")]:
        try:
            classed[db.stem if db.suffix else db.name] = \
                reference_classes.reference_class(db.stem if db.suffix else db.name)
        except reference_classes.UnknownReference as exc:
            pre.require(False, str(exc))
    pre.done(args.preflight)
    # A RUN WITH NO VIRAL INDEX CANNOT REPORT A VIRAL CALL, and that is a legitimate
    # configuration said out loud rather than refused. It is printed and carried into the
    # manifest because zero calls from a run that searched a viral index and zero calls
    # from a run that could not make one look identical in the output - the same rule as
    # "record no significant hits as an explicit census".
    can_call_viral = sorted(k for k, c in classed.items()
                            if c in reference_classes.VIRAL_CLASSES)
    print(f"reference classes: {json.dumps(classed, sort_keys=True)}; "
          f"viral calls can come from: {can_call_viral or 'NOTHING ON THIS RUN'}",
          flush=True)

    args.work.mkdir(parents=True, exist_ok=True)
    args.out.mkdir(parents=True, exist_ok=True)
    t_start = time.perf_counter()

    contigs = dict(read_fasta(args.contigs))
    lens = {k: len(v) for k, v in contigs.items()}
    cov = {}
    for k in contigs:
        m = HEADER.search(k)
        if m:
            cov[k] = float(m.group(2))

    # ---- ribosomal identification, kept separate from everything else
    #
    # Why its own route. The biggest step on the subtraction curve is this sample's own
    # assembly, and PR #14 found evidence that ribosomal sequence is leaking into the
    # protein side of the same trick (ribosomal reads came out LESS peptide-absent than
    # other reads, which cannot happen against an index of real proteins). On the
    # nucleotide side the equivalent worry is that the assembly's big step is partly
    # ribosomal RNA that SILVA missed - legitimate removal, but it belongs to the rRNA
    # tier, not to "sequence unknown to databases". Splitting the contigs this way lets
    # the self-assembly step be reported with ribosomal contigs excluded as well as
    # included, which is the check that decides whether that step survives.
    timings: dict[str, float] = {}
    rrna_hit: set[str] = set()
    rrna_evidence: dict[str, dict] = {}
    if args.silva_mmi and Path(args.silva_mmi).exists():
        import mappy
        t0 = time.perf_counter()
        sidx = mappy.Aligner(str(args.silva_mmi), preset="sr", n_threads=args.threads)
        for k, v in contigs.items():
            best, bestref = 0, None
            for a in sidx.map(v):
                if a.mlen > best:
                    best, bestref = a.mlen, a.ctg
            if best >= args.rrna_min_mlen:
                rrna_hit.add(k)
                # The ribosomal route has no identity to report, so it reports what it
                # actually used: matching bases and the reference. Writing a percent
                # identity here would invent a number of a different kind.
                rrna_evidence[k] = {"matching_bases": best, "reference": bestref,
                                    "of_contig": round(best / max(1, len(v)), 4)}
        timings["silva_contigs"] = time.perf_counter() - t0
        del sidx

    # ---- nucleotide identification
    fa = args.work / "contigs.fa"
    with open(fa, "w") as h:
        for k, v in contigs.items():
            h.write(f">{k}\n{v}\n")
    k2_sweep, k2_hit, k2_evidence = {}, set(), {}
    for conf in args.k2_confidence:
        out = args.work / f"k2_{conf}.out"
        t0 = time.perf_counter()
        cmd = [str(args.classify_bin), "-H", str(args.k2_db / "hash.k2d"),
               "-t", str(args.k2_db / "taxo.k2d"), "-o", str(args.k2_db / "opts.k2d"),
               "-M", "-p", str(args.threads), "-T", str(conf), "-O", str(out), str(fa)]
        subprocess.run(cmd, check=True, capture_output=True)
        timings[f"kraken2_conf{conf}"] = time.perf_counter() - t0
        hit = set()
        with open(out) as h:
            for line in h:
                _st, name, taxid, _l, _hits = line.rstrip("\n").split("\t")
                if taxid != "0":
                    hit.add(name)
                    if conf == args.operating_confidence:
                        # Kraken2 gives a taxon and a confidence, never an identity, and
                        # the two are not interchangeable: a taxid is a name, a percent
                        # identity is a distance. Recorded as what it is.
                        k2_evidence[name] = {"taxid": taxid, "confidence": conf,
                                             "db": args.k2_db.name}
        k2_sweep[f"{conf:.2f}"] = len(hit) / len(contigs)
        if conf == args.operating_confidence:
            k2_hit = hit
        out.unlink(missing_ok=True)

    # ---- protein identification
    # evidence[(contig, index)] is the removal's own justification, carried out of this
    # script so that nothing downstream has to re-derive it from a boolean. SPEC 2.1(i), 5.
    #
    # THE KEY IS THE PAIR, AND IT USED TO BE THE CONTIG ALONE. One row per contig, kept by
    # maximum bitscore across every index, means the index that happened to score highest is
    # the only one that leaves this script - so a contig with a viral hit AND a higher-scoring
    # cellular hit is recorded as cellular and its viral evidence does not exist downstream.
    # That is the second half of the defect `results/holdout_cascade/` found: the first half
    # was that no output said which class the index was, and this half is that for a contig
    # matching two indexes the viral row could be gone before anyone asked. Keeping the best
    # row PER INDEX costs one row per contig per matching index and loses nothing.
    #
    # The identification decision is UNCHANGED: still the maximum bitscore over all indexes
    # against --operating-bitscore. Widening what is recorded must not widen what is
    # subtracted, which is the same rule the column widening above was made under.
    prot_sweep, prot_hit, evidence = {}, {}, {}
    for db in args.dmnd:
        # NO SKIP HERE. It used to read `if not db.exists(): continue`, and that one line
        # defined the production pile against RefSeq viral proteins alone: a declared
        # protein index absent from disk was stepped over, the stage reported success, and
        # `protein_dbs` recorded what existed rather than what was asked for. Every index
        # is checked in the preflight above, so reaching this loop means all of them are
        # on disk; an absent one is a refusal before any search runs.
        tsv = args.work / f"{db.stem}.tsv"
        t0 = time.perf_counter()
        # SPEC 2.1(i) IS A REQUIREMENT ON THE OUTPUT, AND THIS CALL IS WHERE IT WAS FAILED.
        # These columns were already being computed and then thrown away: the loop below
        # kept the maximum bitscore and nothing else, so a contig removed at 66.5% identity
        # and one removed at 99.9% were indistinguishable downstream. results/holdout_cascade/
        # is that failure with a known answer in it - a genome withheld from every index,
        # removed in tier 1 at 66.5% over 620 aa against this tier's threshold of 50, with no
        # trace of the distance in any output. The extra columns (alignment length, E-value,
        # query start and end, query length) cost nothing: DIAMOND has them in hand. qstart
        # and qend are here because identity alone flatters towards "familiar" and coverage
        # is the control that removes most of that bias, so a distance without a coverage is
        # not reportable. The identification decision itself is UNCHANGED - still the maximum
        # bitscore against --operating-bitscore - because widening what is recorded must not
        # quietly widen what is subtracted.
        subprocess.run([str(args.diamond_bin), "blastx", "--db", str(db), "--query", str(fa),
                        "--out", str(tsv), "--threads", str(args.threads), "--outfmt", "6",
                        "qseqid", "sseqid", "pident", "bitscore", "length", "evalue",
                        "qstart", "qend", "qlen", "sstart", "send",
                        "--max-target-seqs", "1",
                        "--evalue", "10", "--sensitive", "--quiet"], check=True)
        timings[f"diamond_{db.stem}"] = time.perf_counter() - t0
        best: dict[str, float] = {}
        with open(tsv) as h:
            for line in h:
                f = line.rstrip("\n").split("\t")
                q, subj, pid, bits = f[0], f[1], float(f[2]), float(f[3])
                aln, ev = int(f[4]), float(f[5])
                qs, qe, qlen = int(f[6]), int(f[7]), int(f[8])
                ss, se = int(f[9]), int(f[10])
                if bits > best.get(q, 0):
                    best[q] = bits
                # The evidence table is keyed on the same comparison the decision uses, so
                # the row kept is the row that caused (or would have caused) the removal -
                # per index, so that one index's best row never deletes another's.
                prev = evidence.get((q, db.stem))
                if prev is None or bits > prev["bitscore"]:
                    evidence[(q, db.stem)] = {
                        "contig": q, "contig_nt": qlen, "index": db.stem, "level": "protein",
                        "subject": subj, "pident": pid, "aln_aa": aln, "evalue": ev,
                        "bitscore": bits,
                        # One HSP per subject at --max-target-seqs 1, so this is the best
                        # subject's coverage of the query and not a union over subjects. The
                        # any-subject union is a different field with a different meaning and
                        # is measured in results/holdout_cascade/, not conflated here.
                        "query_coverage": (round((abs(qe - qs) + 1) / qlen, 4)
                                           if qlen else None),
                        # The HSP's span in query coordinates, normalised so qstart <= qend
                        # (DIAMOND reports a minus-strand hit reversed). These two columns
                        # are what lets `viral_calls.py` ask which index explains a REGION
                        # rather than which has the better score on the contig, which
                        # `results/region_contest/` measured as an 11-fold cut in the viral
                        # route's false-call rate at no sensitivity cost. They cost nothing:
                        # DIAMOND already has them and they were being used for coverage and
                        # then discarded.
                        "qstart": min(qs, qe), "qend": max(qs, qe),
                        # The SUBJECT's span of the same HSP, normalised the same way. It is
                        # what lets `viral_calls.py` ask the question one level up - whether
                        # the matched part OF THE SUBJECT has a better cellular explanation
                        # than the contig found for it - which `results/false_call_cut/`
                        # measured as a further 3.4-fold cut, 1.56% -> 0.45%, again at no
                        # measured sensitivity cost. Same argument as qstart/qend: DIAMOND
                        # already has them, and the column was being discarded.
                        "sstart": min(ss, se), "send": max(ss, se),
                    }
        prot_sweep[db.stem] = {str(b): sum(1 for v in best.values() if v >= b) / len(contigs)
                               for b in (30, 40, 50, 60, 80, 100)}
        prot_hit[db.stem] = {q for q, v in best.items() if v >= args.operating_bitscore}
        tsv.unlink(missing_ok=True)

    identified = set(k2_hit)
    for s in prot_hit.values():
        identified |= s
    identified |= rrna_hit
    identified_norrna = identified - rrna_hit
    unidentified = [k for k in contigs if k not in identified]
    tier2 = [k for k in unidentified if lens[k] >= args.min_len]

    id_fa = args.contigs.with_name(args.contigs.stem + "_identified.fa")
    idnr_fa = args.contigs.with_name(args.contigs.stem + "_identified_norrna.fa")
    rr_fa = args.contigs.with_name(args.contigs.stem + "_rrna.fa")
    un_fa = args.contigs.with_name(args.contigs.stem + "_unidentified.fa")
    with open(id_fa, "w") as h:
        for k in identified:
            h.write(f">{k}\n{contigs[k]}\n")
    with open(idnr_fa, "w") as h:
        for k in identified_norrna:
            h.write(f">{k}\n{contigs[k]}\n")
    with open(rr_fa, "w") as h:
        for k in rrna_hit:
            h.write(f">{k}\n{contigs[k]}\n")
    with open(un_fa, "w") as h:
        for k in tier2:
            h.write(f">{k}\n{contigs[k]}\n")

    def desc(keys):
        ls = [lens[k] for k in keys]
        cs = [cov[k] for k in keys if k in cov]
        return {
            "contigs": len(keys),
            "bases": sum(ls),
            "len_median": st.median(ls) if ls else None,
            "len_p90": sorted(ls)[int(0.9 * len(ls))] if ls else None,
            "len_max": max(ls) if ls else None,
            "cov_median": st.median(cs) if cs else None,
            "frac_over_500nt": sum(1 for x in ls if x >= 500) / len(ls) if ls else None,
            "frac_over_2x": sum(1 for x in cs if x >= 2) / len(cs) if cs else None,
            "frac_over_500nt_and_2x": (sum(1 for k in keys
                                           if lens[k] >= 500 and cov.get(k, 0) >= 2)
                                       / len(keys)) if keys else None,
        }

    # ---- the removal's own justification, one row per identified contig ------------------
    #
    # WHY THIS FILE EXISTS AND WHY IT IS A FILE. SPEC 5: there is one distance continuum and
    # the tier is a column on it, not a separate table. A contig removed here at family-level
    # distance is still reportable material, so the distance that justified the removal has to
    # leave this script. It did not before: the summary JSON held fractions and the splits held
    # sequence, and nothing held "this one was removed at 66.5% over 620 aa".
    #
    # ROUTES ARE NOT POOLED. A protein row carries an identity and a coverage; a Kraken2 row
    # carries a taxid and a confidence; a ribosomal row carries matching bases. Those are
    # three kinds of number and averaging or mixing them would be comparing two instruments,
    # so `route` is a column and a reader can group on it.
    #
    # THERE IS NO SCORE AND NO ORDERING IN THIS FILE. Ordering by distance is ordering by
    # database proximity, which is the one thing this project does not do: measured on the
    # holdout, identity ordering puts the known-novel genome at the 93.46th percentile of the
    # removed pile. The file is emitted in input order and the consumer joins coverage to it.
    # EVERY ROW CARRIES THE CLASS OF THE INDEX IT CAME FROM. `index` alone made a reader
    # join a database name to background knowledge that lived nowhere, and every consumer
    # downstream skipped that join and treated all of them alike. `reference_classes.py`
    # refuses for an index nobody declared, so a run that searches a new index says so here
    # rather than classing it as background by omission.
    ev_path = args.out / "removal_evidence.tsv"
    cols = ["contig", "contig_nt", "route", "index", "index_class", "subject_or_taxon",
            "pident", "aln_aa", "evalue", "bitscore", "query_coverage", "qstart", "qend",
            "sstart", "send",
            "matching_bases", "confidence", "tier"]
    n_rows = 0
    ev_rows: list[dict] = []
    with open(ev_path, "w") as h:
        h.write("\t".join(cols) + "\n")
        for k in contigs:
            if k not in identified:
                continue
            tier = "rrna" if k in rrna_hit else "identified_norrna"
            rows = []
            for db in args.dmnd:
                e = evidence.get((k, db.stem))
                if e is None or e["bitscore"] < args.operating_bitscore:
                    continue
                rows.append({"route": "protein", "index": e["index"],
                             "subject_or_taxon": e["subject"], "pident": e["pident"],
                             "aln_aa": e["aln_aa"], "evalue": e["evalue"],
                             "bitscore": e["bitscore"],
                             "query_coverage": e["query_coverage"],
                             "qstart": e.get("qstart"), "qend": e.get("qend"),
                             "sstart": e.get("sstart"), "send": e.get("send")})
            if k in k2_evidence:
                g = k2_evidence[k]
                rows.append({"route": "kraken2", "index": g["db"],
                             "subject_or_taxon": g["taxid"],
                             "confidence": g["confidence"]})
            if k in rrna_evidence:
                r = rrna_evidence[k]
                rows.append({"route": "rrna", "index": "silva",
                             "subject_or_taxon": r["reference"],
                             "matching_bases": r["matching_bases"],
                             "query_coverage": r["of_contig"]})
            if not rows:
                # Identified by a route that recorded nothing is a bug, not an empty row, so
                # it is written as an explicit unknown rather than omitted. An absent row and
                # a row that says nothing was recorded are different facts.
                rows.append({"route": "unrecorded", "index": "",
                             "subject_or_taxon": "ROUTE DID NOT RECORD ITS EVIDENCE"})
            for r in rows:
                r.update({"contig": k, "contig_nt": lens[k], "tier": tier})
                r["index_class"] = (reference_classes.reference_class(r["index"])
                                    if r["index"] else "")
                h.write("\t".join("" if r.get(c) is None else str(r.get(c, ""))
                                   for c in cols) + "\n")
                n_rows += 1
                ev_rows.append(dict(r))

    # ---- the viral calls: the 'like X' half of 'new AND like X' --------------------------
    #
    # WHY THIS IS AN OUTPUT AND NOT A FILTER ON THE ONE ABOVE. A reader of a run looks at
    # what the run reports, and `removal_evidence.tsv` is the subtrahend's receipt - the
    # three published tools in `results/opensource_bench/` all emit a call list and hapax
    # emitted none, which is why all three report the withheld genome and hapax did not.
    # This file is that list, on SPEC 5.1's continuum: a subject, a distance, a coverage,
    # and a band label that is a reading beside the number rather than a call.
    #
    # NO THRESHOLD IS ADDED AND NO CODE IS RE-TYPED. A row is a call because it already
    # cleared --operating-bitscore, the same floor that removed the contig, and the reading
    # is `viral_calls.calls_from_rows` - the one implementation, shared with the
    # `viralcalls` stage that re-reads a committed evidence table. Two copies of this rule
    # is the shape of the two bugs `experiments/SHARED.md` records.
    vc_path = args.out / "viral_calls.tsv"
    viral_rows, viral_census = viral_calls.calls_from_rows(
        ev_rows, operating_bitscore=args.operating_bitscore)
    viral_calls.write_calls(vc_path, viral_rows)
    viral_contigs = {r["contig"] for r in viral_rows}

    result = {
        "contigs_file": str(args.contigs),
        "contigs": len(contigs),
        "bases": sum(lens.values()),
        "operating_point": {"kraken2_confidence": args.operating_confidence,
                            "diamond_bitscore": args.operating_bitscore,
                            "kraken2_db": args.k2_db.name,
                            "protein_dbs": [d.stem for d in args.dmnd],
                            # Every declared index is searched or the stage
                            # refused, so this is both what was asked for and
                            # what was opened. It used to be filtered by
                            # `if d.exists()`, which made the two silently
                            # differ in the only place a reader could check.
                            "protein_dbs_declared": [str(d) for d in args.dmnd]},
        "kraken2_confidence_sweep": k2_sweep,
        "protein_bitscore_sweep": prot_sweep,
        # ---- the viral calls, as an explicit census ----------------------------------
        # An empty call list and a run that could not make a call look identical, so the
        # denominator, the classes in play and the indexes that could have produced one
        # are all here beside the count. `results/known_positive/` exists because a
        # hit-only denominator read 0.707 where the asked-for denominator read 0.097.
        # ---- the viral calls, as an explicit census ----------------------------------
        # An empty call list and a run that could not make a call look identical, so the
        # denominator, the classes in play and the indexes that could have produced one
        # are all here beside the count. `results/known_positive/` exists because a
        # hit-only denominator read 0.707 where the asked-for denominator read 0.097.
        "viral_calls": {**viral_census,
                        "contigs_asked": len(contigs),
                        "frac_of_library": len(viral_contigs) / len(contigs),
                        "indexes_declared_on_this_run": classed,
                        "file": str(vc_path)},
        "reference_class_provenance": reference_classes.provenance_fields(),
        "identified_frac": len(identified) / len(contigs),
        "identified_bases_frac": sum(lens[k] for k in identified) / sum(lens.values()),
        "route_nucleotide_only": len(k2_hit - set().union(*prot_hit.values())) / len(contigs)
        if prot_hit else None,
        "route_protein_only": (len(set().union(*prot_hit.values()) - k2_hit) / len(contigs)
                               if prot_hit else None),
        "all": desc(list(contigs)),
        "identified": desc(list(identified)),
        "rrna_contigs": desc(list(rrna_hit)),
        "rrna_contig_frac": len(rrna_hit) / len(contigs),
        "rrna_bases_frac": (sum(lens[k] for k in rrna_hit) / sum(lens.values())
                            if rrna_hit else 0.0),
        "identified_excluding_rrna": desc(list(identified_norrna)),
        "unidentified": desc(unidentified),
        "tier2_population": desc(tier2),
        "tier2_min_len": args.min_len,
        "removal_evidence": {
            "file": str(ev_path),
            "rows": n_rows,
            "a_row_is": ("one route's justification for removing one contig. There is no "
                         "score on this table and no ordering in this file"),
            "routes_are_not_pooled": ("protein carries identity and coverage, kraken2 a "
                                      "taxid and a confidence, rrna matching bases; three "
                                      "kinds of number, so group on `route`"),
            "upper_bound_warning": ("every identity is measured against the indexes this "
                                    "run was given, so it is an upper bound on distance"),
        },
        "files": {"identified": str(id_fa),
                  "identified_excluding_rrna": str(idnr_fa),
                  "rrna_contigs": str(rr_fa),
                  "unidentified_tier2": str(un_fa),
                  "removal_evidence": str(ev_path),
                  "viral_calls": str(vc_path)},
        "index_bytes": {"kraken2": dir_bytes(args.k2_db / "hash.k2d"),
                        **{d.stem: dir_bytes(d) for d in args.dmnd}},
        "timings_seconds": timings,
    }
    (args.out / "contig_identification.json").write_text(json.dumps(result, indent=2))
    (args.out / "contig_identification_manifest.json").write_text(json.dumps({
        "script": "experiments/classify_contigs.py",
        "git_sha": git_sha(),
        # The convention's own test, which this manifest was failing. A -dirty SHA names
        # HEAD and not the code that ran, so two runs can carry the same SHA and different
        # code; the content hash pins the bytes whatever the tree looked like. Taken HERE,
        # when the manifest is written, not at startup - see CLAUDE.md.
        "script_sha256": hashlib.sha256(
            Path(__file__).resolve().read_bytes()).hexdigest(),
        "parameters": {k: (str(v) if isinstance(v, Path) else
                           [str(x) for x in v] if isinstance(v, list) else v)
                       for k, v in vars(args).items()},
        "wall_seconds": time.perf_counter() - t_start,
        "python": platform.python_version(),
        "platform": platform.platform(),
    }, indent=2))
    fa.unlink(missing_ok=True)
    print(json.dumps({k: v for k, v in result.items()
                      if k not in ("files", "index_bytes", "timings_seconds")}, indent=2))


if __name__ == "__main__":
    main()
