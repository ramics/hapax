"""Select the distant-range panel from the RefSeq viral release, and write it as a declaration.

WHY THIS IS NOT `dna_panel_fetch.py`. That script reads forty hand-chosen accessions out of a
committed declaration and fetches them from efetch. Forty accessions chosen by a person are a
selection nobody can audit for difficulty: they were picked because they were familiar, which
in a divergence benchmark is the same as picking the well-sampled end. This script inverts the
direction - the RELEASE is the source, a declared rule picks from it, and the declaration is
the OUTPUT. The rule is auditable, the release is hashed, and re-running it on the same release
with the same seed reproduces the panel exactly.

WHY THE RELEASE FILE AND NOT efetch. The panel needs three things per genome: the nucleotide
sequence, its CDS translations, and its taxonomic lineage. The gbff carries all three in one
file whose hash can be recorded, so the panel, the held-out index and the taxonomy are all
functions of one artefact. Fetching the same information through three efetch rettypes gives
three chances for the panel and its index to be built from different releases - which is the
failure `holdout_indexes.py` guards with `--allow-mismatch`, and is why data/MANIFEST.md has
to record that its 19,641 records are not PR #29's 19,650.

WHY MEDIAN LENGTH AND NOT THE TYPE SPECIES. A family's type species is usually its
best-studied member, which means the most relatives in the index and the most markers in
geNomad's profile set. Selecting type species would populate the near end of the very axis
this experiment is built to probe. The median-length complete genome is a rule with no
relation to how well studied the record is.

WHY FAMILIES ARE SAMPLED IN SIZE TERCILES. 204 DNA and 146 RNA families both exceed the 80
the panel wants, so a rule has to choose. Taking the largest families selects for many
relatives (easy); taking the smallest selects for few (hard). Either would be a difficulty
choice disguised as a sampling rule. Stratifying by the number of records in the family and
drawing equally from the three terciles spans both ends in a recorded proportion, and the
per-tercile retention is reported, so if difficulty tracks family size that is visible
instead of baked in. Declared as amendment 1 of experiments/distant_range.json before any
arm ran.
"""
from __future__ import annotations

import argparse
import gzip
import hashlib
import json
import random
import statistics
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))

import provenance

#: The molecule words RefSeq's LOCUS line uses. Mapped rather than substring-matched on
#: "DNA", because `ms-DNA` and `cRNA` both exist in the release and a bare `in` test reads
#: `cRNA` as RNA correctly but by accident.
MOLECULE_TYPE = {
    "DNA": "DNA", "ss-DNA": "DNA", "ds-DNA": "DNA", "ms-DNA": "DNA",
    "RNA": "RNA", "ss-RNA": "RNA", "ds-RNA": "RNA", "cRNA": "RNA", "mRNA": "RNA",
}


def sha256(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def family_of(lineage: str) -> str | None:
    """The ICTV family, which is the lineage token ending in -viridae.

    Read off the lineage rather than looked up, because the gbff's own ORGANISM block is the
    provenance the release carries; a taxonomy API call would date from a different day. A
    record with no -viridae token is unplaced at family rank and is counted as such, never
    guessed from its genus.
    """
    for token in lineage.replace(";", " ").split():
        if token.endswith("viridae"):
            return token
    return None


def parse_gbff(path: Path) -> list[dict]:
    """One row per record: accession, length, molecule, lineage, and every CDS translation.

    Streamed rather than loaded: the release is 455 MB compressed and holding every
    translation of every record at once is not needed for a 160-genome panel, but the
    selection rule needs every record's length and family before it can choose, so the
    lengths and families are kept and the translations are kept too - 175.8 Maa of protein is
    ~180 MB of string, which fits, and a second pass over the gbff to fetch the chosen
    genomes' proteins would be a second chance for the two passes to disagree.
    """
    rows: list[dict] = []
    cur: dict | None = None
    org: list[str] = []
    in_org = False
    in_translation = False
    translation: list[str] = []
    protein_id: str | None = None
    with gzip.open(path, "rt") as fh:
        for line in fh:
            if line.startswith("LOCUS"):
                parts = line.split()
                cur = {"accession": parts[1], "length": int(parts[2]),
                       "molecule": parts[4] if len(parts) > 4 else "",
                       "lineage": "", "organism": "", "proteins": []}
                org, in_org, in_translation, translation, protein_id = [], False, False, [], None
            elif cur is None:
                continue
            elif line.startswith("  ORGANISM"):
                in_org, org = True, [line[12:].strip()]
            elif in_org and line.startswith("            "):
                org.append(line.strip())
            elif in_org:
                in_org = False
                cur["organism"] = org[0] if org else ""
                cur["lineage"] = " ".join(org[1:])
            elif '/protein_id="' in line:
                protein_id = line.split('"')[1]
            elif '/translation="' in line:
                in_translation = True
                translation = [line.split('"', 1)[1].strip()]
                if translation[0].endswith('"'):
                    in_translation = False
                    cur["proteins"].append({"protein_id": protein_id,
                                            "aa": translation[0].rstrip('"')})
                    translation, protein_id = [], None
            elif in_translation:
                piece = line.strip()
                if piece.endswith('"'):
                    in_translation = False
                    translation.append(piece.rstrip('"'))
                    cur["proteins"].append({"protein_id": protein_id,
                                            "aa": "".join(translation)})
                    translation, protein_id = [], None
                else:
                    translation.append(piece)
            elif line.startswith("//"):
                rows.append(cur)
                cur = None
    return rows


def eligible(rows: list[dict], min_proteins: int, min_length: int) -> list[dict]:
    """Records that can carry the experiment at all, with the census of what was dropped.

    A genome with no CDS translation cannot have its own proteins removed from the index, so
    `self` and every identity tier would be undefined for it - that is an eligibility fact,
    not a result, and it is the reason this filter exists rather than a quality judgement.
    """
    out = []
    for r in rows:
        family = family_of(r["lineage"])
        kind = MOLECULE_TYPE.get(r["molecule"])
        if family is None or kind is None:
            continue
        if len(r["proteins"]) < min_proteins or r["length"] < min_length:
            continue
        out.append({**r, "family": family, "kind": kind})
    return out


def census(rows: list[dict], kept: list[dict], min_proteins: int, min_length: int) -> dict:
    """An explicit census of what the filter removed, because 'no significant hits' and a
    search that never ran look identical (CLAUDE.md), and the same is true of a panel that
    excluded a whole class of record silently."""
    no_family = sum(1 for r in rows if family_of(r["lineage"]) is None)
    unknown_mol = sum(1 for r in rows if MOLECULE_TYPE.get(r["molecule"]) is None)
    molecules = {}
    for r in rows:
        molecules[r["molecule"]] = molecules.get(r["molecule"], 0) + 1
    return {
        "records_in_release": len(rows),
        "unplaced_at_family_rank": no_family,
        "molecule_word_not_declared": unknown_mol,
        "molecule_words_seen": molecules,
        "below_min_proteins_or_length": len(rows) - no_family - len(kept),
        "min_proteins": min_proteins,
        "min_length": min_length,
        "eligible": len(kept),
    }


def pick(rows: list[dict], kind: str, want: int, seed: int) -> tuple[list[dict], dict]:
    """One genome per family, families drawn equally from three family-size terciles.

    Returns the chosen rows and the tercile bookkeeping, which the report needs: if
    retention tracks how well sampled a family is, that has to be visible as a column rather
    than absorbed into the panel's composition.
    """
    by_family: dict[str, list[dict]] = {}
    for r in rows:
        if r["kind"] == kind:
            by_family.setdefault(r["family"], []).append(r)
    families = sorted(by_family, key=lambda f: (-len(by_family[f]), f))
    if not families:
        raise ValueError(f"no {kind} families survived the eligibility filter")
    third = max(1, len(families) // 3)
    terciles = {"large": families[:third], "medium": families[third:2 * third],
                "small": families[2 * third:]}
    rng = random.Random(f"{seed}:{kind}")
    chosen: list[dict] = []
    per = want // 3
    order = ["large", "medium", "small"]
    quotas = {name: per for name in order}
    for i in range(want - per * 3):
        quotas[order[i]] += 1
    for name in order:
        pool = sorted(terciles[name])
        rng.shuffle(pool)
        for family in pool[:quotas[name]]:
            members = sorted(by_family[family], key=lambda r: (r["length"], r["accession"]))
            median = members[len(members) // 2]
            chosen.append({**median, "family_size": len(members), "family_tercile": name})
    return chosen, {name: len(terciles[name]) for name in order}


def write_panel(chosen: list[dict], out_dir: Path) -> dict:
    r"""The genome FASTA and the CDS-translation FASTA, both from the gbff this run parsed.

    THE HEADERS ARE efetch's SHAPE ON PURPOSE: `>lcl|{accession}_prot_{protein_id}_{ordinal}`.
    A friendlier `>{protein_id}|{accession}` was the first version and it was wrong, because
    `opensource_bench_protein_tier.self_removed_fasta` - which CLAUDE.md requires be imported
    rather than re-typed - reads the parent accession out of exactly this shape with
    `_prot_(.+)_\d+$`, and against any other shape it matches nothing, finds no panel
    accessions and exits. Writing the shape the shared module already parses is what makes
    the `self` tier here the same operation `results/bench_matched/` reported, so the two
    columns are comparable.
    """
    out_dir.mkdir(parents=True, exist_ok=True)
    genomes = out_dir / "panel_genomes.fna"
    proteins = out_dir / "panel_cds_aa.faa"
    n_prot = 0
    with proteins.open("w") as fh:
        for row in chosen:
            acc = row.get("versioned_accession") or row["accession"]
            for i, p in enumerate(row["proteins"], start=1):
                pid = p["protein_id"] or f"cds{i}"
                fh.write(f">lcl|{acc}_prot_{pid}_{i}\n{p['aa']}\n")
                n_prot += 1
    return {"genome_fasta": str(genomes), "protein_fasta": str(proteins),
            "proteins_written": n_prot}


def write_genomes(chosen: list[dict], fna_gz: Path, out: Path) -> dict:
    """The nucleotide sequences, streamed out of the release's own genomic FASTA.

    A separate file from the gbff because the gbff's ORIGIN block is 60-column, space-grouped
    and lower-case, and reconstructing sequence from it is a parser nobody needs: the release
    ships the same records as FASTA. It CHECKS that every chosen accession was found, because
    a genome missing from the FASTA would make a query the tools never see while every table
    still names it.
    """
    # The gbff's LOCUS line carries the accession WITHOUT its version ("NC_001447") while
    # the genomic FASTA's header carries it WITH one ("NC_001447.1"). Matching the two
    # literally finds nothing, and the first version of this function raised on all 160
    # genomes for exactly that reason. The base accession is the join key and the versioned
    # one is recorded, so the panel names the bytes it actually got.
    wanted = {r["accession"] for r in chosen}
    found: dict[str, str] = {}
    with gzip.open(fna_gz, "rt") as fh, out.open("w") as wfh:
        keep = False
        for line in fh:
            if line.startswith(">"):
                versioned = line[1:].split()[0]
                base = versioned.split(".")[0]
                keep = base in wanted
                if keep:
                    found[base] = versioned
            if keep:
                wfh.write(line)
    for row in chosen:
        row["versioned_accession"] = found.get(row["accession"])
    missing = sorted(wanted - set(found))
    if missing:
        raise ValueError(f"{len(missing)} chosen accessions are not in {fna_gz.name}: "
                         f"{missing[:5]}")
    return {"genomes_written": len(found)}


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--gbff", type=Path, required=True,
                    help="RefSeq viral genomic gbff.gz - the selection's single source")
    ap.add_argument("--fna", type=Path, required=True,
                    help="RefSeq viral genomic fna.gz, the same release")
    ap.add_argument("--out", type=Path, required=True)
    ap.add_argument("--declaration", type=Path,
                    default=Path(__file__).resolve().parent / "distant_panel.json")
    ap.add_argument("--per-type", type=int, default=80)
    ap.add_argument("--min-proteins", type=int, default=1)
    ap.add_argument("--min-length", type=int, default=500)
    ap.add_argument("--seed", type=int, default=1)
    args = ap.parse_args()

    rows = parse_gbff(args.gbff)
    kept = eligible(rows, args.min_proteins, args.min_length)
    stats = census(rows, kept, args.min_proteins, args.min_length)

    chosen: list[dict] = []
    terciles = {}
    for kind in ("DNA", "RNA"):
        part, tcount = pick(kept, kind, args.per_type, args.seed)
        chosen.extend(part)
        terciles[kind] = tcount

    args.out.mkdir(parents=True, exist_ok=True)
    # The genomes go first: that pass is what resolves each record's VERSIONED accession
    # from the release's FASTA, and the CDS headers written next have to carry the same
    # versioned accession as the genome the tools are given, or `self` removal and the
    # tool runs would be keyed on two different spellings of the same genome.
    files = write_genomes(chosen, args.fna, args.out / "panel_genomes.fna")
    files.update(write_panel(chosen, args.out))

    declaration = {
        "what_this_is": "The distant-range panel, SELECTED by experiments/distant_range_panel.py "
                        "from the RefSeq viral release named below under the rule in that "
                        "script's docstring and amendment 1 of experiments/distant_range.json. "
                        "An output, not a hand-written list: re-running the script on the same "
                        "release with the same seed reproduces it.",
        "seed": args.seed,
        "rule": "one genome per family, the family's median-length eligible record, families "
                "drawn equally from three family-size terciles",
        "release": {
            "gbff": args.gbff.name, "gbff_sha256": sha256(args.gbff),
            "fna": args.fna.name, "fna_sha256": sha256(args.fna),
        },
        "census": stats,
        "family_terciles_available": terciles,
        "panel": [{k: r[k] for k in ("accession", "versioned_accession", "organism", "family", "kind", "length",
                                     "family_size", "family_tercile")}
                  | {"n_proteins": len(r["proteins"])} for r in chosen],
    }
    args.declaration.write_text(json.dumps(declaration, indent=2) + "\n")

    manifest = {
        "script": "experiments/distant_range_panel.py",
        **provenance.provenance(__file__),
        "seed": args.seed,
        "parameters": {"per_type": args.per_type, "min_proteins": args.min_proteins,
                       "min_length": args.min_length, "gbff": str(args.gbff),
                       "fna": str(args.fna)},
        # The declaration's own content hash, so "pre-declared" is checkable rather than
        # asserted: an amendment made after this run changes it.
        "declaration_sha256": provenance._sha(
            Path(__file__).resolve().parent / "distant_range.json"),
        "release": declaration["release"],
        "census": stats,
        "chosen": len(chosen),
        "families": len({r["family"] for r in chosen}),
        "files": files,
    }
    (args.out / "panel_manifest.json").write_text(json.dumps(manifest, indent=2) + "\n")
    print(json.dumps({"chosen": len(chosen),
                      "families": len({r["family"] for r in chosen}),
                      **files, "census": stats}, indent=2))


if __name__ == "__main__":
    main()
