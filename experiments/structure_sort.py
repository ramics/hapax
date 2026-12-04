"""A structural profile over the genes the family sort could not place.

WHY THIS EXISTS, AND WHERE IT SITS. `family_sort.py` reduces the unidentified pile to four
findings and leaves a residue: on SRR34217566's corrected pile, **322 of 542 genes that
neither a pairwise search against published viral proteins nor a Pfam profile at the
gathering cutoff reached**. That residue is where the tool's own question lives -- a thing that resembles
nothing measured is either genuinely unlike anything, or it is a relative too distant for
an amino-acid comparison to see. The two look identical from here, and only a more
sensitive comparison can tell them apart.

This stage runs after the family sort, on exactly that residue, and never on the assembly:
handing it the placed genes would report a placement rate that is a property of the input
(the same trap `enrich.py` names for the family sort itself).

**Which pile matters here, measured.** `results/redefine_pile/` found that half the
committed 24,442-contig pile was identifiable by a Swiss-Prot index the stage had been
given and never opened. On the corrected 11,491-contig pile the family sort places 35.79%
of genes rather than 81.74%, the ribosomal-protein block that dominated the old headline
is gone, and all three viral structural calls survive. So the residue this stage is for is
both smaller and harder than the first version of it, and a count taken on the old pile is
a count about bacterial housekeeping that should not have been there.

WHAT IT IS NOT. It is not a novelty score, and SPEC §1.1 holds here as everywhere: this is
a search, it answers *is this already known*, and its score ordering tracks database
proximity. A gene placed here has been given the second half of "new AND like X" -- the
X -- and nothing about how new it is. The distance is the identity column, reported beside
the family and never folded into it.

THE COMPARISON, AND WHY IT REACHES FURTHER
------------------------------------------
Measured in the sibling repository (`ramics/cognate`, `notes/deep_families.md` §9-§10, PR
12) on the shared SCOPe ASTRAL-40 superfamily-holdout benchmark -- 1,803 splits, 5,526
positives, 2.7M scored rows, every number at a matched false-positive rate rather than at
a nominal E-value, because a nominal E-value is not an operating point across alphabets:

  * An amino-acid profile recovers **0.052** of held-out family members below 10% identity
    with HMMER's default filters, **0.082** with them off (the filters are amino-acid
    calibrated and were starving it; see below).
  * The same profile machinery reading 3Di structural tokens recovers **0.293**.
  * A 3Di profile whose null model, emission prior and training alignment are all
    calibrated for that alphabet recovers **0.374** -- 4.6x the served amino-acid profile,
    1.28x the uncalibrated token profile, 171 paired wins to 43.
  * Foldseek's own aligner recovers 0.645 and is still the best thing there is, and it
    needs coordinates. This stage exists because a contig has none.

The gain is largest where this stage operates. On viral positives the calibrated profile
reads **0.280 against the uncalibrated profile's 0.190** and the amino-acid profile's
0.174, and in the deepest band 0.311 against 0.162.

Above 20% identity a plain amino-acid profile beats it. That is why this is a stage that
runs on what the cheaper arms could not place and never instead of them: it is a deep
instrument, not a better one.

THE OPERATING POINT, IMPORTED AND THEN CHECKED
----------------------------------------------
The bit threshold is cognate's matched-false-positive-rate threshold for this exact arm,
passed in with `--threshold` and recorded with the run that fitted it. It is not chosen
here, because there is no labelled negative among these genes to choose it from.

**An imported operating point is an assumption about a population, and cognate measured
this one to fail for the amino-acid arm**: at the amino-acid threshold the benchmark
fitted, 28.1% of shuffled ORFs placed. The structural arm's threshold held with 0 of
1,395. So this stage carries the check rather than the conclusion: the null below is run
through the identical path at the identical threshold, and a run whose null fires reports
that beside its count instead of reporting the count alone.

THE NULL, AND WHY IT IS THE CONTIGS
-----------------------------------
`shuffle_control.dinuc_shuffle` through `shuffle_arm`, imported and never reimplemented
(CLAUDE.md: the same naive copy shipped twice in two days and supplied 304 of 304 of a
null's significant hits). It shuffles the **contigs**, not the proteins, so the ORF caller
and ProstT5 are both inside the control -- a null that started from the real ORFs would
never test the step that decides what a protein is, nor the step that decides what shape it
has. It is length- and dinucleotide-matched per contig, which is what makes the length
gradient below readable.

WHAT IS MEASURED, AND THE TWO BIASES THAT COME WITH IT
------------------------------------------------------
  * **Length.** A bit score grows with alignable length, so a fixed bit threshold is a
    length filter: cognate measured 1.2% of genes at or under 150 aa placed against 42.7%
    above 400. The direction is stated with every count. What says this is a sensitivity
    gradient and not a false-positive gradient is the per-contig matched null: the loudest
    of 1,395 shuffled queries read 14.4 bits against a 94.85 threshold, a 6.6x margin.
    Short genes are being missed, not long ones invented.
  * **The translator, on viral sequence.** ProstT5 agrees with observed 3Di at 0.64 per
    residue on bacterial chains and **0.47 on viral ones** (cognate §9f, measured on
    length-matched PDB chains; release date buys nothing, organism does). Every number
    here is of predicted tokens, so the viral end of it is bounded by that and the bound
    is in the manifest.

THE LIBRARY. SCOPe ASTRAL-40 superfamilies with at least two members, from a committed
token corpus (`--scop-tokens`, the JSON cognate's `scripts/scop_tokens.py` writes). The
library side runs on token strings as much as the query side, which is what lets a family
be used whose members' coordinates this machine does not hold.

    python experiments/structure_sort.py --seed 1 \\
        --calls results/family_sort/family_calls_s1.tsv \\
        --contigs data/berlin/unidentified.fa.gz \\
        --scop-tokens data/scop/astral40_3di.json \\
        --prostt5 data/prostt5 --foldseek .../foldseek \\
        --threshold 94.85364532470705 \\
        --threshold-from "ramics/cognate runs/deep_families/report_sprof_nofilt, fpr=1e-3" \\
        --work work/structure_sort --table structure_calls_s1.tsv \\
        --out structure_sort_s1.json
"""
from __future__ import annotations

import argparse
import collections
import gzip
import hashlib
import json
import os
import random
import subprocess
import sys
import tempfile
import time
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))

import provenance  # noqa: E402
import shuffle_control  # noqa: E402
import token_profile as TP  # noqa: E402

#: The ORF id this stage joins on. `family_sort.py` writes `{contig}__orf{i}` and this
#: stage re-calls the ORFs rather than reading sequences the repository does not commit,
#: so the ids have to agree exactly or the join is silently about different proteins.
ORF_ID = "{contig}__orf{index}"


class StageRefused(RuntimeError):
    """Raised rather than reporting a count whose population is not what it says."""


def read_fasta(path: Path) -> dict[str, str]:
    opener = gzip.open if str(path).endswith(".gz") else open
    out, name, chunks = {}, None, []
    with opener(path, "rt") as handle:
        for line in handle:
            if line.startswith(">"):
                if name:
                    out[name] = "".join(chunks)
                name, chunks = line[1:].split()[0], []
            else:
                chunks.append(line.strip())
    if name:
        out[name] = "".join(chunks)
    return out


def unplaced_genes(calls: Path) -> list[dict]:
    """The rows where neither arm of the family sort fired.

    Both conditions, not either: a gene a Pfam profile placed is not what this stage is
    for, and including it would report a rate dominated by sequence the cascade can
    already name.
    """
    rows = []
    with calls.open() as handle:
        header = handle.readline().rstrip("\n").split("\t")
        for line in handle:
            row = dict(zip(header, line.rstrip("\n").split("\t")))
            if row.get("placed_at_gathering") != "True" and \
                    row.get("relative_significant") != "True":
                rows.append(row)
    if not rows:
        raise StageRefused(
            f"{calls} has no row where both placed_at_gathering and "
            "relative_significant are False. Either the family sort placed everything, "
            "or this is not that table."
        )
    return rows


def call_orfs(seqs: dict[str, str], min_aa: int) -> dict[str, str]:
    """pyrodigal in meta mode, the same call the family sort makes.

    Meta mode because a contig is not a genome: there is no training set in one contig,
    and the single-genome mode fitted on this input would be fitted on the thing being
    measured.
    """
    import pyrodigal
    finder = pyrodigal.GeneFinder(meta=True)
    out = {}
    for name in sorted(seqs):
        for i, gene in enumerate(finder.find_genes(seqs[name].encode()), 1):
            protein = gene.translate().rstrip("*")
            if len(protein) >= min_aa:
                out[ORF_ID.format(contig=name, index=i)] = protein
    return out


def recall_wanted(seqs: dict[str, str], wanted: list[dict], min_aa: int
                  ) -> dict[str, str]:
    """The unplaced genes' proteins, matched by id against the table that named them.

    A gene the caller does not reproduce, or reproduces at a different length, is a
    refusal rather than a substitution: this stage would otherwise report a structural
    call for a protein the call table is not describing.
    """
    called = call_orfs(seqs, min_aa)
    out, missing, wrong = {}, [], []
    for row in wanted:
        name = row["orf"]
        if name not in called:
            missing.append(name)
            continue
        stated = row.get("aa_len")
        if stated and stated.isdigit() and int(stated) != len(called[name]):
            wrong.append(f"{name} ({len(called[name])} vs {stated})")
        out[name] = called[name]
    if missing:
        raise StageRefused(
            f"{len(missing)} of {len(wanted)} unplaced genes were not reproduced by this "
            f"gene call, e.g. {missing[:3]}. The call table and these contigs are not "
            "the same input."
        )
    if wrong:
        raise StageRefused(
            f"{len(wrong)} recalled proteins differ in length from the call table, e.g. "
            f"{wrong[:3]}."
        )
    return out


def predict_tokens(proteins: dict[str, str], foldseek: Path, model: Path,
                   work: Path, threads: int, cache: Path | None = None
                   ) -> tuple[dict[str, str], dict]:
    """3Di straight from sequence, read out of the database foldseek writes.

    `reach_structure.build_query_db` builds the same database and searches it; this needs
    the strings themselves, which live in the `_ss` flat file beside it. The weights file
    is looked up by several names because the name differs between foldseek releases and
    this account holds the f16 gguf (TOOLS.md: 9-427df8a segfaults on it, 10-941cd33 reads
    it); the pin is what makes it work and the version is recorded.

    A 3Di string that is not residue-for-residue parallel to its protein raises. A profile
    column is a position, so a silent length fix would shift every one of them.
    """
    # THE CACHE IS KEYED BY EACH SEQUENCE'S OWN HASH, not by a digest of the whole set.
    # A set-level digest cannot go stale -- a population that gains a gene misses the
    # cache and is retranslated, which is the property cognate's caches are keyed for --
    # but it also throws away every token when the population changes by one gene, and a
    # ProstT5 pass here is about two CPU hours. Keying on the sequence removes the
    # staleness question instead of guarding against it: the key IS the input, so a hit
    # is the same protein by construction, and a population that loses half its genes
    # reuses the other half. That is not a shortcut around a control -- the null ORFs are
    # keyed the same way and a shuffled sequence that has never been seen is a miss.
    held: dict[str, str] = {}
    if cache and cache.exists():
        held = json.loads(cache.read_text())
    def token_key(seq: str) -> str:
        return hashlib.sha256(seq.encode()).hexdigest()[:24]

    known = {name: held[token_key(seq)] for name, seq in proteins.items()
             if token_key(seq) in held}
    todo = {name: seq for name, seq in proteins.items() if name not in known}
    if not todo:
        return known, {"proteins": len(known), "residues_translated": 0,
                       "ms_per_residue": None, "seconds": 0.0,
                       "from_cache": len(known), "translated": 0,
                       "threads": threads}

    weights = ["prostt5-f16.gguf", "model.gguf", "model.safetensors"]
    if not any((model / w).exists() for w in weights):
        raise StageRefused(
            f"{model} holds none of {weights}; its contents are "
            f"{sorted(p.name for p in model.glob('*'))[:6]}"
        )
    work.mkdir(parents=True, exist_ok=True)
    fasta = work / "queries.faa"
    fasta.write_text("".join(f">{k}\n{todo[k]}\n" for k in sorted(todo)))
    started = time.time()
    db = work / "db"
    done = subprocess.run(
        [str(foldseek), "createdb", str(fasta), str(db),
         "--prostt5-model", str(model), "--threads", str(threads)],
        capture_output=True, text=True, check=False,
    )
    (work / "createdb.log").write_text((done.stdout or "") + (done.stderr or ""))
    if done.returncode != 0 or not (work / "db_ss").exists():
        raise StageRefused(
            f"foldseek createdb wrote no 3Di database ({done.returncode}). Its own "
            f"output is in {work / 'createdb.log'}:\n"
            + ((done.stdout or "") + (done.stderr or ""))[-1500:]
        )
    headers = _read_db(work / "db_h")
    tokens = _read_db(work / "db_ss")
    residues = _read_db(work / "db")
    out = {}
    for key, header in headers.items():
        name = header.strip().split()[0]
        if len(tokens[key]) != len(residues[key]):
            raise StageRefused(
                f"{name}: 3Di length {len(tokens[key])} != sequence length "
                f"{len(residues[key])}"
            )
        out[name] = tokens[key]
    absent = sorted(set(todo) - set(out))
    if absent:
        raise StageRefused(f"no 3Di for {len(absent)} proteins, e.g. {absent[:3]}")
    residue_count = sum(len(v) for v in todo.values())
    seconds = round(time.time() - started, 1)
    out.update(known)
    price = {
        "proteins": len(out), "residues_translated": residue_count, "seconds": seconds,
        "ms_per_residue": round(1000 * seconds / max(1, residue_count), 3),
        "threads": threads, "from_cache": len(known), "translated": len(todo),
    }
    if cache:
        cache.parent.mkdir(parents=True, exist_ok=True)
        held.update({token_key(seq): out[name] for name, seq in proteins.items()
                     if name in out})
        cache.write_text(json.dumps(held))
    return out, price


def _read_db(prefix: Path) -> dict[int, str]:
    """One MMseqs flat database as {key: payload}."""
    data = prefix.read_bytes()
    out = {}
    index = prefix.parent / (prefix.name + ".index")
    for line in index.read_text().splitlines():
        if not line.strip():
            continue
        key, offset, length = (int(v) for v in line.split())
        out[key] = data[offset:offset + length].decode().rstrip("\x00\n")
    return out


def read_sccs(path: Path) -> dict[str, str]:
    """Domain id -> SCOPe concise classification, from the ASTRAL FASTA or a TSV.

    WHY THIS IS A SEPARATE INPUT. The token corpus is keyed by domain id alone
    (`d12asa_`) and carries no classification: cognate writes it from the pdbstyle tree,
    where the superfamily is not in the filename. Deriving one from the id is impossible,
    and guessing a grouping would silently build a library of the wrong families -- so the
    mapping is passed in and this raises when it does not cover the corpus.
    """
    out: dict[str, str] = {}
    opener = gzip.open if str(path).endswith(".gz") else open
    with opener(path, "rt") as handle:
        for line in handle:
            if line.startswith(">"):
                parts = line[1:].split()
                if len(parts) >= 2:
                    out[parts[0]] = parts[1]
            elif "\t" in line and not line.startswith(">"):
                domain, sccs = line.rstrip("\n").split("\t")[:2]
                out[domain] = sccs
    if not out:
        raise StageRefused(
            f"{path} yielded no domain-to-sccs mapping. It has to be the ASTRAL FASTA "
            "whose headers read `>d12asa_ a.1.1.1 (A:) ...`, or a two-column TSV."
        )
    return out


def superfamily_members(tokens: dict[str, str], sccs: dict[str, str],
                        min_members: int, cap: int, rng: random.Random
                        ) -> dict[str, list[str]]:
    """SCOPe superfamilies with enough members, capped so one large family cannot dominate.

    A superfamily is the first three fields of the concise classification (`b.1.18` of
    `b.1.18.2`), which is the level cognate's benchmark holds out: the family is held out
    and the rest of the superfamily trains, so a library built at family level would be
    measuring something the benchmark never measured.

    The cap is applied by sampling rather than by taking the first `cap` ids, because
    ASTRAL's ordering is by classification and would take one fold's worth of a
    superfamily that spans several.
    """
    groups: dict[str, list[str]] = collections.defaultdict(list)
    unmapped = []
    for name in sorted(tokens):
        code = sccs.get(name)
        if not code:
            unmapped.append(name)
            continue
        fields = code.split(".")
        if len(fields) < 3:
            unmapped.append(name)
            continue
        groups[".".join(fields[:3])].append(name)
    if len(unmapped) > len(tokens) // 2:
        raise StageRefused(
            f"{len(unmapped)} of {len(tokens)} token strings have no superfamily in the "
            f"mapping, e.g. {unmapped[:3]}. The corpus and the classification are not "
            "the same SCOPe release."
        )
    out = {}
    for sf, members in sorted(groups.items()):
        if len(members) < min_members:
            continue
        out[sf] = sorted(rng.sample(members, cap)) if len(members) > cap else members
    return out


def search_library(queries: dict[str, str], library: dict[str, list[str]],
                   tokens: dict[str, str], threshold: float, threads: int
                   ) -> tuple[dict[str, tuple[str, float]], dict]:
    """Every query's best superfamily, with the sub-threshold scores kept.

    The threshold is applied when the table is written, never here. Discarding
    sub-threshold hits inside the loop throws away the null's score distribution, which is
    the only thing that can say whether the imported threshold transports to this
    population -- and cognate measured one that did not.
    """
    import pyhmmer
    background = TP.token_background(
        {d: tokens[d] for fam in library.values() for d in fam}
    )
    joint, mass = TP.target_frequencies(background)
    block, _ = _digitise(queries)
    best: dict[str, tuple[str, float]] = {}
    failures: dict[str, str] = {}
    started = time.time()
    for sf, members in library.items():
        try:
            profile, _, bg = TP.build_token_profile(
                {d: tokens[d] for d in members}, sf, background=background, joint=joint,
            )
        except Exception as exc:                      # noqa: BLE001 - recorded, not raised
            failures[sf] = f"{type(exc).__name__}: {exc}"
            continue
        for target, (bits, _) in TP.search_profile(
            profile, bg, block, threads=threads, filters=False
        ).items():
            if target not in best or bits > best[target][1]:
                best[target] = (sf, bits)
    # A LIBRARY THAT ENTIRELY FAILED TO BUILD IS A REFUSAL, NOT A ZERO. The failures are
    # recorded per family and the arm carries on, because one unbuildable superfamily is a
    # fact about that superfamily. But when none of them built, the stage would write
    # "0 of 322 genes placed" with a silent null -- which reads exactly like a measured
    # result and is a broken import. That happened: the copied profile builder still
    # imported two helpers from cognate, every family raised ModuleNotFoundError, and the
    # run wrote a clean zero.
    if failures and len(failures) == len(library):
        raise StageRefused(
            f"all {len(library)} profiles failed to build, so the zero below would be a "
            f"statement about this code and not about these genes. First failures: "
            f"{dict(list(failures.items())[:3])}"
        )
    return best, {
        "superfamilies": len(library), "superfamilies_failed": len(failures),
        "failures": dict(list(failures.items())[:5]),
        "mat3di_reconstruction_mass": round(mass, 5),
        "threshold": threshold, "seconds": round(time.time() - started, 1),
        "filters": False,
        "filters_why": "HMMER's heuristic cascade is amino-acid calibrated. Measured in "
                       "cognate: it costs the 3Di arms nothing (identical recall to four "
                       "decimal places at identical thresholds) and costs an amino-acid "
                       "profile 0.095 of its recall, which made it a comparison the "
                       "baseline could not win. Off for both, always.",
    }


def _digitise(seqs: dict[str, str]):
    import pyhmmer
    alphabet = pyhmmer.easel.Alphabet.amino()
    block = pyhmmer.easel.DigitalSequenceBlock(alphabet)
    for name in sorted(seqs):
        block.append(
            pyhmmer.easel.TextSequence(
                name=name.encode(), sequence=seqs[name]
            ).digitize(alphabet)
        )
    return block, alphabet


def shuffle_arm_counting_refusals(seqs: dict[str, str], rng: random.Random) -> tuple[dict[str, str], dict]:
    """The shuffle arm, one contig at a time, counting what it refuses.

    `shuffle_arm` raises for a sequence whose Eulerian walk cannot be completed, and that
    refusal is the point of the module. Counting them one at a time keeps the arm running
    on the rest and records the census, which is the shape `family_sort.py` uses.
    """
    out, refused, identical = {}, [], []
    for name in sorted(seqs):
        try:
            one = shuffle_control.shuffle_arm({name: seqs[name]}, rng, kind="dinuc")
        except shuffle_control.ShuffleFailed as exc:
            refused.append(f"{name} ({len(seqs[name])} nt): {str(exc)[:120]}")
            continue
        # `shuffle_arm` drops a sequence whose shuffle came back as itself rather than
        # passing it through, so a name can be absent for two different reasons and they
        # are counted separately: one is a sequence the walk could not shuffle and the
        # other is one the shuffle could not change. Both are absent from the null, so
        # the null is over what it returned and never over what was asked.
        for key, value in one["shuffled"].items():
            out[f"shuf::{key}"] = value
        if not one["shuffled"]:
            identical.append(name)
    return out, {
        "asked": len(seqs), "shuffled": len(out), "refused": len(refused),
        "dropped_identical": len(identical), "examples": refused[:3],
        "reading": "a contig absent from the null is either one the dinucleotide walk "
                   "refused or one whose shuffle came back as itself; the null is over "
                   "`shuffled` and not over `asked`.",
    }


def null_verdict(null_bits: list[float], threshold: float) -> dict:
    """What the null says about the imported threshold, as a field rather than as prose.

    Three outcomes and they are not two: a null that was scored and stayed silent, a null
    that FIRED -- in which case the count beside it is not readable as a placement, which
    is what cognate measured for the amino-acid arm at its own fitted threshold -- and no
    null at all. The third is recorded as an explicit statement because an empty table and
    a control that never ran look identical (CLAUDE.md).
    """
    fired = [b for b in null_bits if b >= threshold]
    loudest = max(null_bits) if null_bits else None
    return {
        "orfs_scored": len(null_bits),
        "orfs_placed": len(fired),
        "rate": round(len(fired) / len(null_bits), 5) if null_bits else None,
        "loudest_bits": round(loudest, 2) if loudest is not None else None,
        "margin_to_threshold": (
            round(threshold / loudest, 2)
            if loudest is not None and loudest > 0 else None),
        "transports": bool(null_bits) and not fired,
        "reads": ("no null ORF reaches the threshold, so the count beside it is readable "
                  "as a placement at this operating point" if null_bits and not fired else
                  "NULL FIRES: the imported threshold does not transport to this "
                  "population and the count beside it is not readable as a placement"
                  if fired else
                  "no null was scored, so nothing here says the threshold transports"),
    }


def band_of(length: int) -> str:
    for edge, label in ((150, "<=150"), (250, "151-250"), (400, "251-400")):
        if length <= edge:
            return label
    return ">400"


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--calls", type=Path, required=True,
                    help="family_calls_s{seed}.tsv from family_sort.py")
    ap.add_argument("--contigs", type=Path, required=True,
                    help="the unidentified contigs the call table was built from")
    ap.add_argument("--scop-tokens", type=Path, required=True,
                    help="JSON of {'tokens': {astral_header: 3di_string}}")
    ap.add_argument("--scop-sccs", type=Path, required=True,
                    help="the ASTRAL FASTA, or a two-column TSV, mapping each domain id "
                         "to its SCOPe classification. The token corpus is keyed by id "
                         "and carries no classification, so without this there is no "
                         "superfamily to build a profile of.")
    ap.add_argument("--prostt5", type=Path, required=True)
    ap.add_argument("--foldseek", type=Path, default=Path("foldseek"))
    ap.add_argument("--threshold", type=float, required=True,
                    help="the bit threshold, fitted elsewhere. There is no labelled "
                         "negative among these genes to fit one on.")
    ap.add_argument("--threshold-from", required=True,
                    help="where it was fitted, recorded in the manifest. Required so a "
                         "number cannot be quoted without the run that produced it.")
    ap.add_argument("--min-aa", type=int, default=60)
    ap.add_argument("--min-members", type=int, default=2)
    ap.add_argument("--member-cap", type=int, default=40)
    ap.add_argument("--max-families", type=int, default=0,
                    help="cut the library for a smoke run. 0 is every family; any other "
                         "value is recorded and makes the count a lower bound.")
    ap.add_argument("--no-null", dest="null", action="store_false",
                    help="skip the shuffle arm. The manifest records its absence as an "
                         "explicit statement rather than an empty table, and a count "
                         "without it is not readable as a placement.")
    ap.set_defaults(null=True)
    ap.add_argument("--threads", type=int, default=os.cpu_count() or 4)
    ap.add_argument("--seed", type=int, default=1)
    ap.add_argument("--work", type=Path, required=True)
    ap.add_argument("--table", type=Path, required=True)
    ap.add_argument("--out", type=Path, required=True)
    args = ap.parse_args(argv)

    started = time.time()
    rng = random.Random(args.seed)
    args.work.mkdir(parents=True, exist_ok=True)
    args.out.parent.mkdir(parents=True, exist_ok=True)

    wanted = unplaced_genes(args.calls)
    contigs = read_fasta(args.contigs)
    proteins = recall_wanted(contigs, wanted, args.min_aa)
    print(f"{len(proteins)} unplaced genes recalled from {len(contigs)} contigs",
          flush=True)

    null_proteins, null_census = {}, {"run": False, "why": "--no-null was passed"}
    if args.null:
        # Only the contigs the unplaced genes came from, so the null is matched to the
        # population rather than to the pile: a shuffle of contigs whose genes were all
        # placed would be a control for a different question.
        sources = sorted({row["orf"].rsplit("__orf", 1)[0] for row in wanted})
        subset = {name: contigs[name] for name in sources if name in contigs}
        shuffled, null_census = shuffle_arm_counting_refusals(subset, rng)
        null_proteins = call_orfs(shuffled, args.min_aa)
        null_census["run"] = True
        null_census["orfs_called"] = len(null_proteins)
        print(f"{len(null_proteins)} null ORFs from {len(shuffled)} shuffled contigs",
              flush=True)

    tokens_file = json.loads(args.scop_tokens.read_text())
    library_tokens = tokens_file["tokens"] if "tokens" in tokens_file else tokens_file
    sccs = read_sccs(args.scop_sccs)
    library = superfamily_members(library_tokens, sccs, args.min_members,
                                  args.member_cap, rng)
    if args.max_families:
        library = dict(sorted(library.items())[: args.max_families])

    predicted, price = predict_tokens(
        {**proteins, **null_proteins}, args.foldseek, args.prostt5,
        args.work / "prostt5", args.threads, cache=args.work / "tokens.json")
    print(f"3Di in {price['seconds']}s, {price['ms_per_residue']} ms/residue", flush=True)

    best, search_census = search_library(
        predicted, library, library_tokens, args.threshold, args.threads)

    rows = []
    for name in sorted(proteins):
        hit = best.get(name)
        rows.append({
            "orf": name,
            "aa_len": len(proteins[name]),
            "length_band": band_of(len(proteins[name])),
            "superfamily": hit[0] if hit else "",
            "bits": round(hit[1], 2) if hit else "",
            "placed": bool(hit) and hit[1] >= args.threshold,
        })
    with args.table.open("w") as handle:
        handle.write("\t".join(rows[0]) + "\n")
        for row in rows:
            handle.write("\t".join(str(row[k]) for k in rows[0]) + "\n")

    placed = [r for r in rows if r["placed"]]
    null_bits = sorted(
        bits for name, (_, bits) in best.items() if name.startswith("shuf::")
    )
    null_fired = [b for b in null_bits if b >= args.threshold]
    by_band = collections.Counter(r["length_band"] for r in placed)
    asked_band = collections.Counter(r["length_band"] for r in rows)

    summary = {
        "genes_asked": len(rows),
        "placed": len(placed),
        "placed_fraction": round(len(placed) / max(1, len(rows)), 4),
        "distinct_superfamilies": len({r["superfamily"] for r in placed}),
        "scop_classes": dict(sorted(collections.Counter(
            r["superfamily"][0] for r in placed).items())),
        "placed_by_length_band": {
            band: {"asked": asked_band[band], "placed": by_band[band],
                   "fraction": round(by_band[band] / asked_band[band], 4)}
            for band in ("<=150", "151-250", "251-400", ">400") if asked_band[band]
        },
        "length_bias": "a bit score grows with alignable length, so this threshold is a "
                       "length filter. The per-contig matched null below is what says the "
                       "gradient is sensitivity and not false positives.",
        "null": {**null_census, **null_verdict(null_bits, args.threshold)},
        "threshold": args.threshold,
        "threshold_from": args.threshold_from,
        "translator_bound": "ProstT5 agrees with observed 3Di at 0.64 per residue on "
                            "bacterial chains and 0.47 on viral ones (cognate "
                            "notes/deep_families.md 9f, length-matched PDB chains). Every "
                            "token here is predicted, so the viral end of this is bounded "
                            "by that.",
        "not_a_novelty_score": "a search answers whether a thing is already known. A "
                               "placement here is the 'like X' half of 'new AND like X' "
                               "and says nothing about how new the gene is.",
        "search": search_census,
        "prostt5": price,
        "library": {
            "source": provenance.rel(args.scop_tokens),
            "classification": provenance.rel(args.scop_sccs),
            "min_members": args.min_members, "member_cap": args.member_cap,
            "max_families": args.max_families,
        },
        "foldseek_version": subprocess.run(
            [str(args.foldseek), "version"], capture_output=True, text=True,
        ).stdout.strip(),
        "calls": provenance.rel(args.calls),
        "contigs": provenance.rel(args.contigs),
        "table": provenance.rel(args.table),
        "seed": args.seed,
        "threads": args.threads,
        **provenance.provenance(__file__),
        "seconds": round(time.time() - started, 1),
    }
    args.out.write_text(json.dumps(summary, indent=1))
    print(json.dumps({k: v for k, v in summary.items()
                      if k in ("genes_asked", "placed", "placed_fraction", "null")},
                     indent=1))
    return 0


if __name__ == "__main__":
    sys.exit(main())
