"""Rebuild the 995-fragment plasmid negative arm from NCBI, when Zenodo cannot be reached.

WHY THIS EXISTS, AND WHY IT IS NOT A SHORTCUT. The arm is normally drawn by
`public_bench_sets.py` from Zenodo 4297575 `genomes-plasmid.fna.gz`. On 2026-12-06
zenodo.org answered 504 or timed out for every request from this container over forty
minutes, having answered `results/plasmid_ambiguity/`'s staging hours earlier, so the arm
could not be drawn. It can be REBUILT exactly instead, because
`results/plasmid_ambiguity/tiers.tsv` commits, for all 995 fragments, the record accession
WITH ITS VERSION, the record length, and the fragment's start offset - which determines the
fragment completely. The sequence comes from NCBI, which is where Zenodo's file came from.

WHAT MAKES IT A REPRODUCTION RATHER THAN A SUBSTITUTION. Three checks, each of which stops
the run:
  * every record fetched must have exactly the length `tiers.tsv` recorded for it. A
    different length is a different sequence version and the fragment would not be the
    published one;
  * every one of the 995 published fragment identifiers must be produced, and no other;
  * downstream, `mobile_gene_gate.py --expect neg_plasmid_b1500:995/377/188/137` asserts
    the published protein-tier, contest and shipped-route counts against the rebuilt arm
    before any gate arm is read. Those counts come from searching 1.5 Mbp against a
    722,823-protein index and a 326,000-entry comparator; reproducing all four from a
    rebuilt FASTA is a strong statement that the rebuild is the same arm, and a weak one is
    not enough to go on.

THE SHUFFLED TWIN IS REBUILT THE SAME WAY, through `shuffle_control.shuffle_arm` with
`random.Random(seed + 7)`, which is what `public_bench_sets.emit` calls per arm - a fresh
generator per arm, so the twin depends on this arm's sequences and nothing else.
"""

from __future__ import annotations

import argparse
import csv
import json
import random
import sys
import time
import urllib.parse
import urllib.request
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))

import provenance  # noqa: E402
import shuffle_control  # noqa: E402

EUTILS = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi"
BAND = 1500


def wanted(tiers: Path) -> dict[str, dict]:
    """fragment id -> accession, record length and start offset, from the committed tiers."""
    out = {}
    with tiers.open() as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            out[row["fragment"]] = {"accession": row["accession"],
                                    "record_len": int(row["record_len"]),
                                    "frag_start": int(row["frag_start"])}
    if not out:
        raise SystemExit(f"{tiers} holds no rows")
    return out


def fetch(accessions: list[str], batch: int, pause: float) -> dict[str, str]:
    """Record sequences from efetch, in batches, with the accession as written."""
    seqs: dict[str, str] = {}
    for i in range(0, len(accessions), batch):
        chunk = accessions[i:i + batch]
        q = urllib.parse.urlencode({"db": "nuccore", "id": ",".join(chunk),
                                    "rettype": "fasta", "retmode": "text"})
        for attempt in range(6):
            try:
                with urllib.request.urlopen(f"{EUTILS}?{q}", timeout=180) as fh:
                    text = fh.read().decode()
                break
            except Exception as exc:  # noqa: BLE001 - reported, then retried
                if attempt == 5:
                    raise SystemExit(f"efetch failed for {chunk[0]}...: {exc}")
                time.sleep(2 ** attempt)
        name = None
        buf: list[str] = []
        for line in text.splitlines():
            if line.startswith(">"):
                if name:
                    seqs[name] = "".join(buf)
                name, buf = line[1:].split()[0], []
            elif name:
                buf.append(line.strip())
        if name:
            seqs[name] = "".join(buf)
        time.sleep(pause)
        print(f"  {min(i + batch, len(accessions))}/{len(accessions)}", flush=True)
    return seqs


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--tiers", type=Path, required=True)
    ap.add_argument("--out", type=Path, required=True, help="sets-style directory")
    ap.add_argument("--seed", type=int, default=1)
    ap.add_argument("--batch", type=int, default=20)
    ap.add_argument("--pause", type=float, default=0.4)
    args = ap.parse_args()
    arms = args.out / "arms"
    arms.mkdir(parents=True, exist_ok=True)
    want = wanted(args.tiers)
    accs = sorted({v["accession"] for v in want.values()})
    print(f"{len(want)} fragments over {len(accs)} records", flush=True)
    seqs = fetch(accs, args.batch, args.pause)
    missing = [a for a in accs if a not in seqs]
    if missing:
        raise SystemExit(f"efetch did not answer for {len(missing)} records "
                         f"({missing[:5]}): the arm cannot be rebuilt incomplete, because "
                         f"a short arm reads as a lower false-call rate")
    frags, wrong = {}, []
    for frag, meta in sorted(want.items()):
        seq = seqs[meta["accession"]]
        if len(seq) != meta["record_len"]:
            wrong.append((meta["accession"], len(seq), meta["record_len"]))
            continue
        s = meta["frag_start"]
        frags[frag] = seq[s:s + BAND]
    if wrong:
        raise SystemExit(f"{len(wrong)} records differ in length from the committed arm "
                         f"({wrong[:5]}): a different length is a different sequence "
                         f"version and the fragment would not be the published one")
    short = {k: len(v) for k, v in frags.items() if len(v) != BAND}
    if short:
        raise SystemExit(f"{len(short)} fragments are not {BAND} nt: {list(short)[:5]}")
    if set(frags) != set(want):
        raise SystemExit("the rebuilt arm is not the published fragment set")
    _write(frags, arms / "neg_plasmid_b1500.fna")
    res = shuffle_control.shuffle_arm(frags, random.Random(args.seed + 7), kind="dinuc")
    _write(res["shuffled"], arms / "neg_plasmid_b1500_shuffled.fna")
    _write(seqs, arms / "neg_plasmid.fna")
    man = {"seed": args.seed, "fragments": len(frags), "records": len(seqs),
           "band": BAND, "source": "NCBI efetch nuccore, rettype=fasta",
           "tiers": str(args.tiers),
           "why_not_zenodo": "zenodo.org answered 504 or timed out for every request from "
                             "this container; the arm is rebuilt from the accessions, "
                             "versions, record lengths and offsets committed in tiers.tsv",
           "shuffle_drop_census": {k: v for k, v in res.items() if k != "shuffled"},
           "provenance": provenance.provenance(Path(__file__))}
    (args.out / f"plasmid_arm_rebuild_s{args.seed}.json").write_text(
        json.dumps(man, indent=1, default=str) + "\n")
    print(json.dumps({k: v for k, v in man.items()
                      if k not in ("provenance", "shuffle_drop_census")}, indent=1))


def _write(seqs: dict[str, str], path: Path) -> None:
    with path.open("w") as fh:
        for name in sorted(seqs):
            fh.write(f">{name}\n")
            seq = seqs[name]
            for i in range(0, len(seq), 60):
                fh.write(seq[i:i + 60] + "\n")


if __name__ == "__main__":
    main()
