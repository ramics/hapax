"""The comparator 81.74% never had: the same path over contigs the cascade DID name.

WHY THIS EXISTS. `results/family_sort/` reports that 81.74% of the unidentified pile's
genes land in a curated Pfam family. Its arms are real / dinucleotide-shuffled / non-viral,
and the non-viral arm is ONE contig and 11 genes of E. coli -- which calibrates the viral
ROLE channel, correctly, and leaves the placement share with no comparator at all. A share
with no known-positive beside it cannot distinguish "the pile is recognisable" from "this
atlas places four fifths of any coding sequence you give it", and those are opposite
findings about the same number.

The comparator is in the same run directory and costs one more pass: the 1,279 contigs of
at least 1,000 nt that the cascade's own indexes DID identify. It is the right arm for
three reasons. It is real environmental sequence from this sample, not a reference genome,
so it carries the sample's assembly errors and fragment lengths. It is length-matched by
accident (1,279 contigs against the pile's 1,597, the same floor), which matters because
placement is weakly length-dependent -- 0.626 below 80 aa against ~0.84 above. And its
identification is independent of Pfam: these contigs were named by Kraken2 or by DIAMOND
against proteins, so a Pfam placement on them is not the atlas agreeing with itself.

THE THREE ARMS, AND WHY ALL THREE RUN IN ONE PASS AGAINST ONE ATLAS.

  * `pile_as_committed` -- the 1,597 contigs `results/family_sort/` scored. A REPRODUCTION:
    the atlas here is assembled per family from the InterPro API because the pinned bulk
    file is unreachable from this container (`fetch_pfam_api.py`), so this arm says whether
    81.74% survives a different copy of Pfam. A provenance change forces a re-run and this
    is that re-run.
  * `identified` -- the known positive.
  * `pile_redefined` -- the 476 contigs surviving `redefine_pile.py`. The residue measured
    rather than inferred: `pile_definition_effect.py` derives its share arithmetically from
    the committed table, and this arm is the independent confirmation of that derivation on
    a different atlas.

Each arm carries `family_sort.py`'s own dinucleotide-shuffled control, so a null is
reported per arm rather than borrowed across them.

WHAT IT CANNOT SAY. Nothing about accuracy: there is still no independent label for these
contigs. The known positive bounds the placement share from ABOVE in the sense that matters
-- if the pile and the identified contigs place at the same rate, the share is a property
of the atlas and the sequence type, not of the pile -- but a gap between them is not a
measurement of novelty, because a search cannot answer "is this new" (SPEC 1.1).

`experiments/family_sort.py` is PR #67 and is invoked, not reimplemented: it owns the ORF
caller, the two arms, the operating points and the grouping, and a second copy of any of
those would be a second instrument reading one quantity. Its content hash is recorded here
per arm so a reader can tell which version produced which arm.

Usage:
  python3 -I experiments/known_positive_arm.py --seed 1 \\
      --contigs results/prod_SRR34217566/sample_contigs.fa.gz \\
      --pfam data/db/pfam/Pfam-A.hmm \\
      --viral-proteins data/db/prot/viral.1.protein.faa.gz \\
      --pile results/prod_SRR34217566/run_s1/contigs.jsonl \\
      --identified work/arms/identified_norrna_1000.jsonl \\
      --pile-redefined results/redefine_pile/pile_after_s1.txt \\
      --min-contig-nt 1000 --threads 4 \\
      --work work/known_positive --out results/known_positive --tag s1
"""
from __future__ import annotations

import argparse
import hashlib
import json
import subprocess
import sys
import time
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))

import loud
import provenance

ROOT = Path(__file__).resolve().parents[1]


def names_file(src: Path, dest: Path) -> Path:
    """`family_sort.py --names` wants a JSONL with a `contig` key per line.

    A plain list of contig names (what `redefine_pile.py` writes) is converted here rather
    than in either script, so neither has to learn the other's file format.
    """
    if src.suffix == ".jsonl":
        return src
    dest.parent.mkdir(parents=True, exist_ok=True)
    with open(dest, "w") as h:
        for line in open(src):
            name = line.strip()
            if name:
                h.write(json.dumps({"contig": name, "source": str(src)}) + "\n")
    return dest


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--seed", type=int, default=1)
    ap.add_argument("--contigs", type=Path, required=True)
    ap.add_argument("--pfam", type=Path, required=True)
    ap.add_argument("--viral-proteins", type=Path, required=True)
    ap.add_argument("--nonviral", type=Path,
                    default=ROOT / "tests/fixtures/genomes/background_ecoli.fa")
    ap.add_argument("--pile", type=Path, required=True)
    ap.add_argument("--identified", type=Path, required=True)
    ap.add_argument("--pile-redefined", type=Path, required=True)
    ap.add_argument("--min-contig-nt", type=int, default=1000)
    ap.add_argument("--threads", type=int, default=4)
    ap.add_argument("--arms", nargs="+",
                    default=["pile_as_committed", "identified", "pile_redefined"])
    ap.add_argument("--work", type=Path, default=ROOT / "work/known_positive")
    ap.add_argument("--out", type=Path, default=ROOT / "results/known_positive")
    ap.add_argument("--tag", default="s1")
    ap.add_argument("--preflight", action="store_true")
    args = ap.parse_args()

    family_sort = ROOT / "experiments/family_sort.py"
    pre = loud.Preflight("known_positive_arm.py")
    pre.file(family_sort, "experiments/family_sort.py (PR #67; invoked, not reimplemented)")
    pre.file(args.contigs, "assembly")
    pre.file(args.pfam, "Pfam-A.hmm atlas")
    pre.file(args.viral_proteins, "published viral proteins for the pairwise arm")
    pre.file(args.pile, "committed unidentified pile")
    pre.file(args.identified, "contigs the cascade identified")
    pre.file(args.pile_redefined, "re-derived pile")
    pre.done(args.preflight)

    args.work.mkdir(parents=True, exist_ok=True)
    args.out.mkdir(parents=True, exist_ok=True)
    t_start = time.perf_counter()

    sources = {
        "pile_as_committed": args.pile,
        "identified": args.identified,
        "pile_redefined": names_file(args.pile_redefined,
                                     args.work / "pile_redefined.jsonl"),
    }
    arms: dict[str, dict] = {}
    for arm in args.arms:
        src = sources[arm]
        work = args.work / arm
        out = args.out / arm
        out.mkdir(parents=True, exist_ok=True)
        t0 = time.perf_counter()
        loud.run_tool([sys.executable, "-I", str(family_sort),
                       "--contigs", args.contigs, "--names", src,
                       "--pfam", args.pfam, "--viral-proteins", args.viral_proteins,
                       "--nonviral", args.nonviral,
                       "--min-contig-nt", args.min_contig_nt,
                       "--threads", args.threads, "--seed", args.seed,
                       "--work", work, "--out", out / f"family_sort_{args.tag}.json",
                       "--table", out / f"family_calls_{args.tag}.tsv"],
                      f"family_sort.py on arm {arm}")
        got = json.loads((out / f"family_sort_{args.tag}.json").read_text())
        arms[arm] = {
            "names": str(src),
            "census": got["census"],
            "atlas": got.get("atlas"),
            "operating_points": got.get("operating_points"),
            "controls": got.get("controls"),
            "seconds": time.perf_counter() - t0,
        }
        print(f"{arm}: {got['census']['orfs_asked']} genes, "
              f"{got['census']['profile_share_at_gathering']:.4f} at gathering")

    def share(arm: str, key: str = "profile_share_at_gathering"):
        return arms[arm]["census"][key] if arm in arms else None

    comparison = {
        "question": ("does the pile's family-placement share differ from the share on "
                     "contigs this cascade could already name"),
        "what_a_gap_means": ("a gap says the pile is less recognisable than named sequence "
                             "of the same kind and length. It does NOT say the pile is "
                             "novel: a search cannot answer 'is this new' (SPEC 1.1), and "
                             "this is two searches"),
        "what_no_gap_means": ("if the two shares are equal, the placement share is a "
                              "property of the atlas and of coding sequence in general, "
                              "and carries no information about the pile"),
        "the_pairwise_shares_are_not_comparable_across_arms": (
            "and this is the mirror image of the defect that made this experiment "
            "necessary. `pile_as_committed` and `pile_redefined` were DEFINED by failing a "
            "DIAMOND search against RefSeq viral proteins, and family_sort's pairwise arm "
            "re-searches the same 722,823 proteins at a looser cutoff -- selected against. "
            "`identified` was defined partly by SUCCEEDING at a search against those same "
            "proteins -- selected for. So the pairwise column runs downhill on one arm and "
            "uphill on the other, by construction, and only the PROFILE column is a fair "
            "comparison: Pfam was never applied at pile-definition time to any arm."),
        "arms": arms,
        "shares_at_gathering": {a: share(a) for a in arms},
        "shares_at_evalue": {a: share(a, "profile_share_at_evalue") for a in arms},
        "pairwise_shares": {a: share(a, "pairwise_share") for a in arms},
        "viral_role_shares": {a: share(a, "viral_role_share") for a in arms},
        "family_sort_script_sha256_16": hashlib.sha256(
            family_sort.read_bytes()).hexdigest()[:16],
        "wall_seconds": time.perf_counter() - t_start,
    }
    (args.out / f"known_positive_{args.tag}.json").write_text(
        json.dumps(comparison, indent=2))
    (args.out / f"manifest_{args.tag}.json").write_text(json.dumps({
        "script": "experiments/known_positive_arm.py",
        **provenance.provenance(__file__),
        "invoked": {"experiments/family_sort.py":
                    hashlib.sha256(family_sort.read_bytes()).hexdigest()},
        "parameters": {k: (str(v) if isinstance(v, Path) else
                           [str(x) for x in v] if isinstance(v, list) else v)
                       for k, v in vars(args).items()},
        "wall_seconds": time.perf_counter() - t_start,
    }, indent=2))


if __name__ == "__main__":
    main()
