#!/usr/bin/env python3
"""Gather the EXTERNAL evidence that says what each record in the plasmid negative set is.

WHY THIS EXISTS. `results/plasmid_calls/` ends on a sentence about what it does not have:
*"either a negative set whose phage-plasmid and prophage regions are annotated, so that a
removed call can be adjudicated rather than counted"*. SPEC 12.16 carries it. hapax reads
13.77% of 995 real plasmid fragments as viral against geNomad's 0.6%, and the 188 survivors
of its region contest are transposases, relaxases, partition ATPases and invertases - genes
plasmids and the phages that mobilise them genuinely share. Until the negative set's own
labels are adjudicable, a number measured on it is an upper bound on error and nothing
sharper, which `experiments/public_benchmarks.json` has said about `vs2_plasmids` from the
day it was declared.

THIS SCRIPT PRODUCES NO TIER AND NO RATE. It only collects, per record, what four external
sources say, with coordinates where they have any. The rule that turns that into tiers is
`experiments/plasmid_ambiguity.json`, declared before any of this ran, and it is applied by
`experiments/plasmid_ambiguity.py`. Collection and judgement are separate files so that the
judgement can be re-read against the same evidence without re-fetching it.

THE FOUR CHANNELS, AND WHY NONE OF THEM MAY CONSULT HAPAX.
  * `pp` - Pfeifer & Rocha 2024 (Nat Commun, CC BY 4.0), Supplementary Dataset 1: 25,275
    mobile elements with an NCBI accession and a class, 1,416 of them phage-plasmids. The
    largest published phage-plasmid catalogue keyed to accessions, by a group that is
    neither this repo nor any tool compared here. It is also the only source anywhere that
    carries the NEGATIVE statement - a record in its `Plasmid` class was screened and not
    called a phage-plasmid.
  * `hallmark` - virion structural hallmark genes by Pfam profile HMM at each family's own
    curated gathering cutoff. The families are selected from Pfam-A's own names and
    descriptions by the word list in the declaration, which makes this a NAME test on a
    curated field, the same class of instrument as the comparator's four-word viral filter.
  * `cds` - the record's own NCBI product names and their coordinates, from
    `efetch rettype=fasta_cds_aa`. The deposit's curated annotation, written before any of
    these tools existed.
  * `genomad` - parsed by `plasmid_ambiguity.py` from a geNomad run, because it is the only
    instrument here that predicts prophage BOUNDARIES. Its circularity (geNomad is also the
    tool being compared) is declared and carried into the report.

WHY THE PROTEIN SOURCE IS NCBI'S AND NOT A GENE CALLER'S. The hallmark scan runs on the
record's deposited CDS translations, so a hallmark's coordinates are the curators' CDS
coordinates and the fragment-overlap test is exact. Records efetch does not answer for are
counted in the census and fall back to nothing, never to silence read as cleanliness.
"""
from __future__ import annotations

import argparse
import collections
import gzip
import hashlib
import json
import re
import sys
import time
import urllib.parse
import urllib.request
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))

import provenance
from family_sort import profiles  # the gathering-cutoff pyhmmer pass, imported not retyped

EUTILS = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils"


def sha256(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def declaration(path: Path) -> dict:
    """The declared rule, read rather than reimplemented. Raises if it is not there."""
    d = json.loads(path.read_text())
    for key in ("the_hallmark_words", "the_tiering_rule", "the_evidence_channels"):
        if key not in d:
            raise SystemExit(f"{path} has no `{key}`; the declaration is not the one this "
                             f"script implements and nothing below it can be read")
    return d


def read_fasta(path: Path):
    op = gzip.open if str(path).endswith(".gz") else open
    name, buf = None, []
    with op(path, "rt") as fh:
        for line in fh:
            if line.startswith(">"):
                if name is not None:
                    yield name, "".join(buf)
                name, buf = line[1:].strip(), []
            else:
                buf.append(line.strip())
    if name is not None:
        yield name, "".join(buf)


def versionless(acc: str) -> str:
    return acc.split("|")[0].rsplit(".", 1)[0]


# --------------------------------------------------------------- the phage-plasmid catalogue


def read_pp(xlsx: Path) -> dict:
    """The published catalogue, as `accession -> {class, group}`, versionless.

    openpyxl in read-only mode: the sheet is 25,276 rows and the file is 751 KB, so this is
    not about memory, it is about not needing pandas in a container that has no pandas.
    """
    import openpyxl

    wb = openpyxl.load_workbook(str(xlsx), read_only=True)
    ws = wb.worksheets[0]
    rows = ws.iter_rows(values_only=True)
    header = [str(c) for c in next(rows)]
    want = ("NCBI_accession", "Group_cluster", "MGE")
    if not all(w in header for w in want):
        raise SystemExit(f"{xlsx} header is {header}; expected {want}. The deposit changed "
                         f"or this is the wrong supplementary file, and a silent column "
                         f"rename would give every record class None.")
    ia, ig, im = (header.index(w) for w in want)
    out, census = {}, collections.Counter()
    for row in rows:
        acc = row[ia]
        if not acc:
            continue
        cls = str(row[im])
        out[versionless(str(acc))] = {"class": cls, "group": str(row[ig])}
        census[cls] += 1
    if not census or "P-P" not in census:
        raise SystemExit(f"{xlsx} yielded classes {dict(census)}; with no `P-P` class there "
                         f"is no phage-plasmid evidence and the whole channel is dead while "
                         f"looking built")
    return {"by_accession": out, "census": dict(census), "sha256": sha256(xlsx),
            "rows": sum(census.values())}


# ------------------------------------------------------------------- the hallmark profiles


def select_hallmarks(pfam_gz: Path, words: list[str], out_hmm: Path) -> dict:
    """The Pfam-A families whose own name or description names a virion structural part.

    A STREAM AND NOT A PARSE. Pfam-A is 658 MB gzipped and the only thing needed per model
    is its NAME, ACC and DESC lines, so each model is buffered until `//` and either written
    out or dropped. Underscores in family names are normalised to spaces before matching,
    because `Phage_capsid` and `phage capsid` are the same claim and a word list that only
    matched descriptions would silently miss the families whose name carries the function.

    MATCHED ON WORD BOUNDARIES, AND THAT IS A DEFECT THIS SELECTION ALREADY CAUGHT. A plain
    substring test selected 498 families, among them `Choline_kinase`, `Carn_acyltransf`
    and `BCCT` - because `choline` contains `holin` - and `Tetraspanin`, because it
    contains `spanin`. Four bacterial metabolic families would have been virion hallmarks,
    and every record carrying a choline transporter would have left the clean tier. Fixed to
    a word-boundary match before any tier was assigned or any rate recomputed, which takes
    the selection to 465 families; the declaration records the change and the count.

    THE MATCHED WORD IS KEPT PER FAMILY, not just the decision, because the declaration
    names `holin`, `endolysin`, `spanin` and `lysis` as words that also label bacterial
    autolysins and colicin-release proteins. A tiering whose only evidence is one of those
    words is a weaker claim than one resting on a terminase, and the robustness variant
    that drops them cannot be computed afterwards unless the word is recorded now.

    THE SELECTION IS RECORDED, NOT SUMMARISED. Every selected accession.version and family
    name goes into the manifest, because a name test is auditable only if the list it
    selected is in the output.
    """
    pats = [(w.lower(), re.compile(r"(?<![a-z])" + re.escape(w.lower()) + r"(?![a-z])"))
            for w in words]
    kept, names, matched = [], [], {}
    model: list[str] = []
    name = acc = desc = ""
    n_models = 0
    with gzip.open(pfam_gz, "rt") as fh, out_hmm.open("w") as out:
        for line in fh:
            model.append(line)
            if line.startswith("NAME "):
                name = line[5:].strip()
            elif line.startswith("ACC "):
                acc = line[4:].strip()
            elif line.startswith("DESC "):
                desc = line[5:].strip()
            elif line.startswith("//"):
                n_models += 1
                hay = (name.replace("_", " ") + " " + desc).lower()
                hit = [w for w, p in pats if p.search(hay)]
                if hit:
                    out.writelines(model)
                    kept.append(acc)
                    names.append(f"{acc}\t{name}\t{desc}")
                    matched[name] = hit
                model, name, acc, desc = [], "", "", ""
    if not kept:
        raise SystemExit(f"no Pfam family matched {len(pats)} hallmark words over "
                         f"{n_models} models; an empty profile library scans cleanly and "
                         f"reads as 'no viral content anywhere'")
    return {"source": str(pfam_gz), "source_sha256": sha256(pfam_gz),
            "models_in_release": n_models, "selected": len(kept),
            "accessions": sorted(kept), "families": sorted(names),
            "matched_words_by_family": matched,
            "words": list(words), "out": str(out_hmm)}


# ------------------------------------------------------------------ the record's own CDS


def efetch_cds(accessions: list[str], out_faa: Path, batch: int, pause: float) -> dict:
    """Every record's deposited CDS translations, with the curators' coordinates.

    POSTed in batches because 1,000 accessions do not fit a URL, and `fasta_cds_aa` because
    its headers carry `[protein=...]` and `[location=...]`, which is both channels - the
    product word and its position - in one request. A batch that fails is RECORDED AND
    RETRIED ONCE, and the accessions still missing afterwards are named in the census: a
    record with no annotation must be visible as unanswered rather than as clean.
    """
    got: dict[str, int] = collections.Counter()
    failed: list[str] = []
    t0 = time.time()
    with out_faa.open("w") as out:
        for i in range(0, len(accessions), batch):
            chunk = accessions[i:i + batch]
            data = urllib.parse.urlencode({
                "db": "nuccore", "id": ",".join(chunk),
                "rettype": "fasta_cds_aa", "retmode": "text"}).encode()
            text = None
            for attempt in (1, 2):
                try:
                    with urllib.request.urlopen(f"{EUTILS}/efetch.fcgi", data=data,
                                                timeout=300) as fh:
                        text = fh.read().decode("utf-8", "replace")
                    break
                except Exception as exc:  # noqa: BLE001 - recorded, not swallowed
                    if attempt == 2:
                        failed.extend(chunk)
                        print(f"batch {i}: {exc}", file=sys.stderr)
                    time.sleep(5)
            if text:
                out.write(text)
                for line in text.splitlines():
                    if line.startswith(">"):
                        m = re.match(r">lcl\|(\S+?)_prot", line)
                        if m:
                            got[versionless(m.group(1))] += 1
            time.sleep(pause)
    answered = sorted(got)
    return {"asked": len(accessions), "answered_records": len(answered),
             "cds_written": sum(got.values()), "unanswered": sorted(
                 set(map(versionless, accessions)) - set(answered)),
             "failed_batches_accessions": failed,
             "seconds": round(time.time() - t0, 1), "out": str(out_faa)}


CDS_HEADER = re.compile(r">lcl\|(?P<acc>\S+?)_prot_\S*?_\d+\s(?P<tags>.*)")


def parse_cds(faa: Path) -> tuple[dict, dict]:
    """`accession -> [ {protein, start, end} ]` plus the translations for the scan.

    A `location=` of `complement(..)`, `join(..)` or `<1..99` is normalised to its extreme
    coordinates: the fragment-overlap test only needs the span, and a join whose parts
    straddle the fragment is still evidence on that fragment.
    """
    ann: dict[str, list] = collections.defaultdict(list)
    seqs: dict[str, str] = {}
    n = 0
    for header, seq in read_fasta(faa):
        m = CDS_HEADER.match(">" + header)
        if not m:
            continue
        acc = versionless(m.group("acc"))
        tags = dict(re.findall(r"\[(\w+)=([^\]]*)\]", m.group("tags")))
        nums = [int(x) for x in re.findall(r"(\d+)", tags.get("location", ""))]
        if not nums:
            continue
        product = tags.get("protein", tags.get("gene", ""))
        n += 1
        key = f"{acc}__cds{n}"
        ann[acc].append({"protein": product, "start": min(nums), "end": max(nums),
                         "query": key})
        if seq:
            seqs[key] = seq.replace("*", "")
    return dict(ann), seqs


# --------------------------------------------------------------------------- the hallmark scan


def scan(seqs: dict[str, str], hmm: Path, threads: int, label: str) -> dict:
    """The gathering-cutoff Pfam pass, through `family_sort.profiles`.

    `profiles` runs both operating points and this uses the GATHERING one only - hmmer
    applying each family's own curated threshold, which is what makes "this protein is in
    this family" mean what Pfam means by it. The E-value pass is kept in the output so the
    census can say how much of the signal sits below the curators' cutoff.
    """
    if not seqs:
        return {"label": label, "queries": 0, "hits": {}, "note":
                "no query proteins; this is an explicit empty census, not a silent zero"}
    res = profiles(seqs, hmm, threads=threads, evalue=1e-3, keep=5)
    hits = {q: rows for q, rows in res["hits"]["gathering"].items()
            if not q.endswith("\0n") and rows}
    below = {q: rows for q, rows in res["hits"]["evalue"].items()
             if not q.endswith("\0n") and rows}
    return {"label": label, "queries": len(seqs), "models_searched": res["models_searched"],
            "seconds": res["seconds"], "proteins_with_a_hallmark": len(hits),
            "proteins_with_a_hallmark_below_gathering": len(below),
            "hits": {q: [{"family": r["family"], "accession": r["accession"],
                          "bits": r["bits"]} for r in rows[:2]] for q, rows in hits.items()}}


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--declaration", type=Path,
                    default=Path(__file__).with_name("plasmid_ambiguity.json"))
    ap.add_argument("--out", type=Path, required=True)
    ap.add_argument("--pp-xlsx", type=Path, default=None)
    ap.add_argument("--pfam-hmm-gz", type=Path, default=None)
    ap.add_argument("--hallmark-hmm", type=Path, default=None,
                    help="where the selected profile library is written, or read from")
    ap.add_argument("--records", action="append", default=[], metavar="LABEL=FASTA",
                    help="a record set whose accessions are fetched and scanned; "
                         "repeatable. LABEL is what the census calls it.")
    ap.add_argument("--proteins", action="append", default=[], metavar="LABEL=FAA",
                    help="protein FASTA to scan directly, for a record set efetch cannot "
                         "answer for (a shuffled twin, a deposit with no accessions)")
    ap.add_argument("--cds-batch", type=int, default=100)
    ap.add_argument("--cds-pause", type=float, default=0.4)
    ap.add_argument("--threads", type=int, default=4)
    ap.add_argument("--seed", type=int, default=1)
    ap.add_argument("--skip-cds", action="store_true",
                    help="reuse an existing CDS FASTA in --out rather than re-fetching")
    args = ap.parse_args()

    decl = declaration(args.declaration)
    args.out.mkdir(parents=True, exist_ok=True)
    man: dict = {"seed": args.seed, "declaration": {
        "path": provenance.rel(args.declaration), "sha256": sha256(args.declaration)}}
    t0 = time.time()

    if args.pp_xlsx:
        pp = read_pp(args.pp_xlsx)
        (args.out / "pp_catalogue.json").write_text(
            json.dumps(pp, indent=1, sort_keys=True) + "\n")
        man["pp_catalogue"] = {k: v for k, v in pp.items() if k != "by_accession"}

    if args.pfam_hmm_gz:
        words = decl["the_hallmark_words"]["virion_structural"]
        sel = select_hallmarks(args.pfam_hmm_gz, words, args.hallmark_hmm)
        (args.out / "hallmark_selection.json").write_text(
            json.dumps(sel, indent=1, sort_keys=True) + "\n")
        man["hallmark_selection"] = {k: v for k, v in sel.items() if k != "families"}

    man["record_sets"] = {}
    for spec in args.records:
        label, path = spec.split("=", 1)
        accs = sorted({versionless(h.split()[0]) for h, _ in read_fasta(Path(path))})
        faa = args.out / f"cds_{label}.faa"
        if args.skip_cds and faa.exists():
            fetched = {"reused": str(faa)}
        else:
            fetched = efetch_cds(accs, faa, args.cds_batch, args.cds_pause)
        ann, seqs = parse_cds(faa)
        (args.out / f"annotation_{label}.json").write_text(
            json.dumps(ann, indent=0, sort_keys=True) + "\n")
        sc = scan(seqs, args.hallmark_hmm, args.threads, label) \
            if args.hallmark_hmm else {}
        (args.out / f"hallmarks_{label}.json").write_text(
            json.dumps(sc, indent=0, sort_keys=True) + "\n")
        man["record_sets"][label] = {
            "fasta": str(path), "records": len(accs), "efetch": fetched,
            "records_with_annotation": len(ann),
            "cds_parsed": sum(len(v) for v in ann.values()),
            "scan": {k: v for k, v in sc.items() if k != "hits"}}

    for spec in args.proteins:
        label, path = spec.split("=", 1)
        seqs = {h.split()[0]: s for h, s in read_fasta(Path(path))}
        sc = scan(seqs, args.hallmark_hmm, args.threads, label)
        (args.out / f"hallmarks_{label}.json").write_text(
            json.dumps(sc, indent=0, sort_keys=True) + "\n")
        man["record_sets"][label] = {"fasta": str(path), "proteins": len(seqs),
                                     "scan": {k: v for k, v in sc.items() if k != "hits"}}

    man["seconds"] = round(time.time() - t0, 1)
    man["provenance"] = provenance.provenance(__file__)
    (args.out / f"evidence_s{args.seed}.json").write_text(
        json.dumps(man, indent=2, sort_keys=True) + "\n")
    print(json.dumps(man, indent=2, sort_keys=True, default=str)[:4000])


if __name__ == "__main__":
    main()
