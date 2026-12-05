"""Build the archaeal-virus protein addition to hapax's index, and the family map for it.

READ `experiments/archaeal_gap.json` FIRST. It is the pre-declaration - the question, the
two arms, six predictions and the refusal conditions - written and committed before any
search of this experiment ran.

WHY THIS EXISTS. hapax's protein tier is `viral.1.protein.faa.gz` and nothing else
(`src/hapax/fetchdb.py`, key `protein`). Measured 2026-12-05 against ICTV VMR MSL41:
**36 of the 82 archaeal-host virus families have zero proteins in that file**, and 33 of
those 36 have proteins in INSDC that RefSeq never curated. Archaeal viruses are 16 of the
160 `results/distant_range/` panel genomes and 4 of its 18 misses at `id35`, three of which
are misses of the bare search rather than of the gates - `results/dna_gap/` named them as
acquisition and stopped there. This script is the acquisition.

WHY THE FAMILY LIST COMES FROM ICTV AND THE FAMILY LABELS DO NOT. VMR's `Host source`
column is the only curated statement of which virus families infect archaea, so it chooses
WHICH families to fetch. But the family a fetched protein is then *labelled* with is read
off its own organism's NCBI lineage by the same `-viridae` rule
`distant_range_panel.family_of` applies to the release's gbff. Two sources of family labels
in one index would make `family_filter` hold out a family under one spelling and leave it
under another, which is a holdout that removes less than it says - the direction that
flatters hapax, and the one this repo has had to withdraw claims over.

WHY DEDUPLICATION IS BY SEQUENCE AND NOT BY ACCESSION ALONE. A RefSeq `YP_` protein is
derived from an INSDC record, so fetching a family from NCBI returns both. Adding a sequence
the index already holds changes no alignment and counting it as an addition would inflate
the arm; so an incoming protein is dropped when its accession is already in the index OR
when its sequence is byte-identical to one in it. What that does NOT do is protect the
holdouts: a non-identical near-relative of a panel genome's own protein survives
deduplication and is exactly the leak the declaration's census is the gate on. Measured in
advance: for 14 of the 16 archaeal panel genomes, GenBank holds a near-equal count of
non-RefSeq proteins. Dedup is an honesty measure about the SIZE of the addition, not a
holdout mechanism; `distant_range.self_subjects` and the leak census are the holdout
mechanism, and both work by identity rather than by accession for this reason.

THE COUNTS ARE A SNAPSHOT AND THE MANIFEST SAYS SO. NCBI's holdings move daily, so this
script records the per-family counts it saw and the date it saw them; a re-run on another
day will differ and the manifest is what makes that visible rather than confusing.
"""
from __future__ import annotations

import argparse
import gzip
import hashlib
import json
import sys
import time
import urllib.parse
import urllib.request
import xml.etree.ElementTree as ET
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))

import provenance
from distant_range_panel import family_of

DECLARATION = Path(__file__).resolve().parent / "archaeal_gap.json"

EUTILS = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils"

#: The two taxa that hold archaeal viruses NCBI has not placed in a family. They are named
#: here rather than discovered, because "unclassified" is not a family and a rule that
#: picked up every taxon whose name contains "archaeal" would also pick up host records.
UNPLACED_TAXA = ("451344", "2136008")

#: eutils without an API key tolerates ~3 requests a second. Everything here is a count or a
#: batch fetch, so the wall clock is minutes and the politeness is free.
PAUSE = 0.4


def _get(url: str, tries: int = 4) -> bytes:
    last: Exception | None = None
    for attempt in range(tries):
        try:
            with urllib.request.urlopen(url, timeout=180) as fh:
                return fh.read()
        except Exception as exc:  # noqa: BLE001 - any transport failure is a retry
            last = exc
            time.sleep(2 * (attempt + 1))
    raise RuntimeError(f"{url} failed {tries} times: {last}")


def _post(endpoint: str, params: dict, tries: int = 4) -> bytes:
    """eutils with the parameters in the BODY, which is the only way for a long id list.

    Measured: a taxonomy esearch over 200 quoted organism names is an 11 kB query string and
    eutils answers 414 Request-URI Too Long, four times, which the retry loop cannot fix
    because it is not a transport failure. eutils documents POST for exactly this, so the
    long calls - the protein fetch and the taxonomy lookup - go through here while the short
    counts stay on GET where a URL is readable in a log.
    """
    data = urllib.parse.urlencode(params).encode()
    last: Exception | None = None
    for attempt in range(tries):
        try:
            req = urllib.request.Request(f"{EUTILS}/{endpoint}", data=data)
            with urllib.request.urlopen(req, timeout=300) as fh:
                return fh.read()
        except Exception as exc:  # noqa: BLE001
            last = exc
            time.sleep(2 * (attempt + 1))
    raise RuntimeError(f"POST {endpoint} with {len(params.get('id', ''))} bytes of ids "
                       f"failed {tries} times: {last}")


def _esearch_ids(term: str, retmax: int = 100000) -> list[str]:
    url = f"{EUTILS}/esearch.fcgi?" + urllib.parse.urlencode(
        {"db": "protein", "term": term, "retmode": "json", "retmax": retmax})
    payload = json.loads(_get(url))["esearchresult"]
    count = int(payload["count"])
    ids = payload.get("idlist", [])
    if count > retmax:
        raise RuntimeError(
            f"{term} matches {count} proteins and only {retmax} were asked for; a silently "
            f"truncated id list would build a smaller addition than the manifest claims")
    return ids


def archaeal_families(vmr_xlsx: Path) -> list[str]:
    """ICTV MSL41 families whose VMR `Host source` is archaea.

    `Host source` is a free-text column with values like "invertebrates, vertebrates", so the
    test is a case-insensitive substring and not equality: "archaea" appearing beside another
    host still means the family has an archaeal member, which is what decides whether its
    proteins are worth fetching.
    """
    import pandas as pd  # local: pandas is not needed by the fetch path's callers

    frame = pd.read_excel(vmr_xlsx, sheet_name="VMR MSL41")
    hosts = frame["Host source"].astype(str)
    fams = sorted({str(f) for f in frame.loc[hosts.str.contains("archaea", case=False),
                                             "Family"] if str(f) not in ("nan", "")})
    if not fams:
        raise SystemExit(
            f"{vmr_xlsx} yields no archaeal-host family. Either the sheet name or the "
            f"'Host source' column has changed, and an addition built from an empty family "
            f"list would read as a control that added nothing")
    return fams


def index_keys(index_faa: Path) -> tuple[set[str], set[str]]:
    """(accessions, sequence hashes) already in the index, for deduplication."""
    accs: set[str] = set()
    seqs: set[str] = set()
    opener = gzip.open if index_faa.suffix == ".gz" else open
    acc = None
    buf: list[str] = []
    with opener(index_faa, "rt") as fh:
        for line in fh:
            if line.startswith(">"):
                if acc is not None:
                    seqs.add(hashlib.sha1("".join(buf).encode()).hexdigest())
                acc = line[1:].split()[0]
                accs.add(acc)
                accs.add(acc.split(".")[0])
                buf = []
            else:
                buf.append(line.strip())
    if acc is not None:
        seqs.add(hashlib.sha1("".join(buf).encode()).hexdigest())
    if not accs:
        raise SystemExit(f"{index_faa} holds no proteins")
    return accs, seqs


def fetch_fasta(ids: list[str], batch: int = 200) -> list[tuple[str, str, str]]:
    """[(accession, organism, sequence)] for a list of NCBI protein UIDs.

    The organism comes off the FASTA header's trailing bracket, which is what efetch writes
    and is the same string the taxonomy lookup below is keyed on. A record whose header
    carries no bracket is kept with an empty organism and counted: it will be unplaced at
    family rank, which is a visible census line rather than a guess.
    """
    out: list[tuple[str, str, str]] = []
    for start in range(0, len(ids), batch):
        chunk = ids[start:start + batch]
        text = _post("efetch.fcgi",
                     {"db": "protein", "rettype": "fasta", "retmode": "text",
                      "id": ",".join(chunk)}).decode("utf-8", "replace")
        acc = org = None
        buf: list[str] = []
        for line in text.splitlines():
            if line.startswith(">"):
                if acc is not None:
                    out.append((acc, org or "", "".join(buf)))
                head = line[1:]
                acc = head.split()[0]
                org = head[head.rfind("[") + 1:head.rfind("]")] if "[" in head and \
                    head.rfind("]") > head.rfind("[") else ""
                buf = []
            elif line.strip():
                buf.append(line.strip())
        if acc is not None:
            out.append((acc, org or "", "".join(buf)))
        time.sleep(PAUSE)
    return out


def lineages(organisms: list[str], batch: int = 100) -> dict[str, str]:
    """organism name -> NCBI lineage string, for the `-viridae` family rule.

    One taxonomy call per distinct organism name, not per protein: a family's proteins share
    a handful of organisms, so this is hundreds of lookups rather than tens of thousands.
    """
    out: dict[str, str] = {}
    names = [o for o in dict.fromkeys(organisms) if o]
    for start in range(0, len(names), batch):
        chunk = names[start:start + batch]
        ids = json.loads(_post("esearch.fcgi", {
            "db": "taxonomy",
            "term": " OR ".join(f'"{n}"[Scientific Name]' for n in chunk),
            "retmode": "json", "retmax": len(chunk) * 2}))["esearchresult"].get("idlist", [])
        time.sleep(PAUSE)
        if not ids:
            continue
        root = ET.fromstring(_post("efetch.fcgi",
                                   {"db": "taxonomy", "retmode": "xml",
                                    "id": ",".join(ids)}))
        for tax in root.findall("Taxon"):
            name = tax.findtext("ScientificName") or ""
            lineage = tax.findtext("Lineage") or ""
            if name:
                out[name] = f"{lineage}; {name}"
        time.sleep(PAUSE)
    return out


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--vmr", type=Path, required=True,
                    help="ICTV VMR MSL41 xlsx: chooses WHICH families to fetch")
    ap.add_argument("--index-faa", type=Path, required=True,
                    help="viral.1.protein.faa.gz, the index being added to")
    ap.add_argument("--out", type=Path, required=True)
    ap.add_argument("--seed", type=int, default=1,
                    help="recorded for the convention; nothing here is stochastic")
    args = ap.parse_args()

    args.out.mkdir(parents=True, exist_ok=True)
    fams = archaeal_families(args.vmr)
    have_acc, have_seq = index_keys(args.index_faa)

    per_family: dict[str, dict] = {}
    wanted: list[str] = []
    for fam in fams:
        ids = _esearch_ids(f'"{fam}"[Organism]')
        refseq = _esearch_ids(f'"{fam}"[Organism] AND srcdb_refseq[prop]')
        per_family[fam] = {"protein_uids": len(ids), "of_which_refseq": len(refseq)}
        wanted.extend(ids)
        time.sleep(PAUSE)
    for taxon in UNPLACED_TAXA:
        ids = _esearch_ids(f"txid{taxon}[Organism:exp]")
        per_family[f"txid{taxon}"] = {"protein_uids": len(ids), "of_which_refseq": None}
        wanted.extend(ids)
        time.sleep(PAUSE)

    uids = list(dict.fromkeys(wanted))
    records = fetch_fasta(uids)
    if len(records) < 0.95 * len(uids):
        raise SystemExit(
            f"asked NCBI for {len(uids)} proteins and parsed {len(records)}; a partial fetch "
            f"would build a smaller addition than every count in this manifest claims")

    lin = lineages([org for _, org, _ in records])

    kept: list[tuple[str, str, str, str]] = []
    census = {"fetched": len(records), "dropped_accession_already_in_index": 0,
              "dropped_sequence_already_in_index": 0, "dropped_empty_sequence": 0,
              "kept": 0, "kept_unplaced_at_family_rank": 0}
    seen_seq: set[str] = set()
    for acc, org, seq in records:
        if not seq:
            census["dropped_empty_sequence"] += 1
            continue
        if acc in have_acc or acc.split(".")[0] in have_acc:
            census["dropped_accession_already_in_index"] += 1
            continue
        digest = hashlib.sha1(seq.encode()).hexdigest()
        if digest in have_seq or digest in seen_seq:
            census["dropped_sequence_already_in_index"] += 1
            continue
        seen_seq.add(digest)
        family = family_of(lin.get(org, "")) or ""
        if not family:
            census["kept_unplaced_at_family_rank"] += 1
        kept.append((acc, org, seq, family))
    census["kept"] = len(kept)
    if not kept:
        raise SystemExit(
            "every fetched protein was already in the index, so this addition adds nothing "
            "and an arm built from it would read as a control that did")

    faa = args.out / "archaeal_addition.faa"
    with faa.open("w") as fh:
        for acc, org, seq, _ in kept:
            fh.write(f">{acc} {org}\n{seq}\n")
    family_map = {acc: fam for acc, _, _, fam in kept}
    (args.out / "archaeal_addition_family.json").write_text(
        json.dumps(family_map, indent=0, sort_keys=True) + "\n")
    (args.out / "archaeal_addition_accessions.txt").write_text(
        "\n".join(sorted(family_map)) + "\n")

    manifest = {
        "script": "experiments/archaeal_addition.py",
        **provenance.provenance(__file__),
        "seed": args.seed,
        "declaration_sha256": provenance._sha(DECLARATION),
        "snapshot_date": time.strftime("%Y-%m-%d"),
        "why_a_snapshot_date": (
            "NCBI's holdings move daily. Every count here is what this run saw; a re-run on "
            "another day differs, and the date is what makes that visible rather than a "
            "disagreement nobody can place."),
        "vmr": {"file": args.vmr.name, "sha256": provenance._sha(args.vmr),
                "archaeal_host_families": len(fams)},
        "index": {"file": args.index_faa.name, "sha256": provenance._sha(args.index_faa),
                  "proteins": len([a for a in have_acc if "." in a])},
        "per_family": per_family,
        "census": census,
        "families_represented_in_the_addition": len({f for f in family_map.values() if f}),
        "files": {"faa": str(faa), "proteins": len(kept),
                  "bytes": faa.stat().st_size,
                  "family_map": str(args.out / "archaeal_addition_family.json")},
    }
    (args.out / "addition_manifest.json").write_text(json.dumps(manifest, indent=2) + "\n")
    print(json.dumps({"kept": len(kept), "census": census,
                      "families": manifest["families_represented_in_the_addition"]},
                     indent=2))


if __name__ == "__main__":
    main()
