"""Assemble Pfam-A.hmm one family at a time from the InterPro API.

WHY THIS EXISTS, AND WHY IT IS NOT THE PINNED ROUTE. `hapax fetch-db` fetches the bulk
`Pfam-A.hmm.gz` from `ftp.ebi.ac.uk`, which is the pin and stays the pin. That host is not
always reachable: from this container on 2026-12-03 every request to it, a 2 KB text file
included, was reset at the connection, while `www.ebi.ac.uk/interpro/wwwapi/` answered 200.
An atlas that cannot be fetched is a stage that cannot run, and "the profile arm did not
run" and "the profile arm found nothing" look identical in an output.

WHAT IT GUARANTEES, AND WHAT IT DOES NOT. Each family's model comes from
`entry/pfam/{ACC}/?annotation=hmm`, which carries `ACC PFxxxxx.NN` and the family's own
curated `GA` gathering thresholds -- so a model fetched this way can be searched at the
cutoff that makes "this sequence is in this family" mean what Pfam means by it, and the
pins are recorded per family by accession.version. It does NOT guarantee the same bytes as
a bulk release file: the concatenation order is accession order, and a family revised
between the bulk build and these requests arrives revised. So the manifest records every
accession.version and a hash over the assembled file, and any result using it names that
hash. Two runs against the same hash are comparable; a run against a different one is not.

It is resumable because it will be interrupted: 53,275 requests at a few per second meet
rate limits, and re-fetching what is already on disk wastes the one resource that is
actually scarce here. Each model is cached as its own file, and the concatenation is a
separate step over the cache.

Usage:
  python3 -I experiments/fetch_pfam_api.py --out data/db/pfam --workers 4
"""
from __future__ import annotations

import argparse
import concurrent.futures as cf
import gzip
import hashlib
import json
import re
import sys
import time
import urllib.error
import urllib.request
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))

import provenance

API = "https://www.ebi.ac.uk/interpro/wwwapi"
ACC_RE = re.compile(r"^ACC\s+(PF\d+\.\d+)", re.M)


def _get(url: str, tries: int = 8, pause: float = 2.0) -> bytes:
    """One request, with retries. Raises rather than returning something short.

    A truncated model file parses as a model with fewer states and would be searched
    without complaint, so a failure here has to stop rather than degrade.

    A 429 IS BACKED OFF HARDER THAN A RESET, AND STILL RAISES IN THE END. Asked for
    53,275 models at any useful concurrency, this API answers 429 rather than slowing
    down, and one 429 killed a run 11,314 models in. A rate limit is the one failure here
    that says "the same request will work later", so it gets a longer, growing wait while
    everything else keeps the short one; what it does not get is a quiet skip, because a
    missing family is an atlas that silently cannot place the thing it holds. The cache
    makes the retry cheap: a restart re-requests only what is not on disk.
    """
    last = None
    for attempt in range(tries):
        try:
            with urllib.request.urlopen(url, timeout=120) as r:
                return r.read()
        except urllib.error.HTTPError as e:
            last = e
            if e.code not in (429, 500, 502, 503, 504):
                raise
            time.sleep(min(60.0, pause * 4 * (attempt + 1)))
        except (urllib.error.URLError, TimeoutError, OSError) as e:
            last = e
            time.sleep(pause * (attempt + 1))
    raise RuntimeError(f"{url}: {last}")


def accessions(cache: Path) -> list[str]:
    """Every Pfam accession, cached, in accession order."""
    f = cache / "accessions.json"
    if f.exists():
        return json.loads(f.read_text())
    out, url = [], f"{API}/entry/pfam/?page_size=200"
    while url:
        page = json.loads(_get(url))
        out += [r["metadata"]["accession"] for r in page["results"]]
        url = page.get("next")
        print(f"\r{len(out)} accessions", end="", flush=True)
    out.sort()
    f.write_text(json.dumps(out))
    print()
    return out


def fetch_one(acc: str, models: Path) -> tuple[str, str | None]:
    """The family's HMM, cached by accession. Returns its accession.version."""
    dest = models / f"{acc}.hmm"
    if dest.exists() and dest.stat().st_size > 0:
        text = dest.read_text()
    else:
        raw = _get(f"{API}/entry/pfam/{acc}/?annotation=hmm")
        try:
            text = gzip.decompress(raw).decode()
        except gzip.BadGzipFile:
            text = raw.decode()
        if "HMMER3" not in text.split("\n", 1)[0]:
            return acc, None
        dest.write_text(text)
    m = ACC_RE.search(text)
    return acc, m.group(1) if m else None


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--seed", type=int, default=1, help="unused; the convention requires it")
    ap.add_argument("--out", type=Path, default=Path("data/db/pfam"))
    ap.add_argument("--workers", type=int, default=4)
    args = ap.parse_args()

    args.out.mkdir(parents=True, exist_ok=True)
    models = args.out / "models"
    models.mkdir(exist_ok=True)
    t0 = time.perf_counter()

    accs = accessions(args.out)
    print(f"{len(accs)} families")
    pins: dict[str, str] = {}
    failed: list[str] = []
    done = 0
    with cf.ThreadPoolExecutor(args.workers) as pool:
        for acc, ver in pool.map(lambda a: fetch_one(a, models), accs):
            done += 1
            if ver:
                pins[acc] = ver
            else:
                failed.append(acc)
            if done % 500 == 0:
                print(f"\r{done}/{len(accs)}  failed {len(failed)}  "
                      f"{time.perf_counter() - t0:.0f}s", end="", flush=True)
    print()

    # One file, in accession order, so the concatenation is a function of the cache.
    whole = args.out / "Pfam-A.hmm"
    h = hashlib.sha256()
    with open(whole, "wb") as out:
        for acc in accs:
            f = models / f"{acc}.hmm"
            if not f.exists():
                continue
            b = f.read_bytes()
            out.write(b)
            h.update(b)
    manifest = {
        "script": "experiments/fetch_pfam_api.py",
        **provenance.provenance(__file__),
        "source": f"{API}/entry/pfam/{{ACC}}/?annotation=hmm",
        "why_not_the_pin": ("the pinned bulk Pfam-A.hmm.gz on ftp.ebi.ac.uk was reset at "
                            "the connection for every request from this container, a 2 KB "
                            "text file included"),
        "families_requested": len(accs),
        "families_written": len(pins),
        "families_failed": failed[:200],
        "families_failed_count": len(failed),
        "pins": pins,
        "atlas_sha256": h.hexdigest(),
        "atlas_sha256_16": h.hexdigest()[:16],
        "atlas_bytes": whole.stat().st_size,
        "wall_seconds": time.perf_counter() - t0,
    }
    (args.out / "atlas_manifest.json").write_text(json.dumps(manifest, indent=2))
    print(f"{len(pins)} models -> {whole} ({whole.stat().st_size} bytes), "
          f"sha256_16 {h.hexdigest()[:16]}, {len(failed)} failed")


if __name__ == "__main__":
    main()
