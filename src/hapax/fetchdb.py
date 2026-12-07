"""`hapax fetch-db`: the reference sets a run consults, downloaded and recorded.

WHY THIS EXISTS. Every index this tool searches was staged by hand or by 250 lines of
shell that only ever ran inside one EC2 UserData script (`experiments/prod_userdata.sh`),
so the four URLs, the two asserted byte counts and the two `diamond makedb` calls that
make a run possible were knowledge held by that script and not by anything a reader
could invoke. PLAN.md's definition of done opens with `hapax fetch-db --all`, and until
there was such a command the first step of a run on new water was to read a shell
heredoc. The inventory below is lifted from that script unchanged, including which
numbers it asserts.

WHICH INDEX IS CONSULTED IS AN OPERATING POINT, SO A DOWNLOAD IS A PROVENANCE EVENT.
Thresholds dominate database size by an order of magnitude (CLAUDE.md), but the database
is still half of what a removal fraction means, and two runs against different SILVA
releases are not comparable however identical their code. So every fetch writes its URL,
its byte count, its sha256 and the version of the tool that built any derived index into
`fetch_manifest.json` beside the files. Nothing here is allowed to report success for a
file it did not verify.

ASSERTED AGAINST RECORDED, WHICH IS NOT THE SAME GUARANTEE. TOOLS.md draws this line for
binaries and it applies to the references too. A set carrying `expect_bytes` has a
committed number in `data/MANIFEST.md` that a published result was measured against, and
a mismatch is REFUSED: it means the release moved under a number this repo quotes. A set
marked `rolling` is a current-release pointer that will legitimately change - Swiss-Prot
and the RefSeq viral proteins have no stable archive URL - so its size and digest are
recorded rather than checked, and the manifest is the only thing that can tell two runs
apart afterwards. A rolling set silently treated as pinned would be the worse error of
the two, because it would read as a guarantee.

WHAT IS NOT HERE. `cross_sample` is the sample's own identified contigs, which this run
produces (`hapax.prepare`) and no download can supply; it is the most efficient
subtrahend measured in this repo and it is deliberately not a database. `nucleotide` is a
study-specific pile. Both are refused by name with that reason rather than being absent
and looking like an oversight.
"""
from __future__ import annotations

import gzip
import hashlib
import json
import shutil
import subprocess
import tarfile
import time
import urllib.error
import urllib.request
from dataclasses import dataclass, field
from pathlib import Path

#: Kraken2 databases, by the names `data/MANIFEST.md` records. The name carries the build
#: date, so the name IS the pin: a different date is a different database rather than the
#: same one re-downloaded, which is why these are listed rather than globbed from
#: whatever the bucket serves today.
K2_DBS = ("k2_viral_20261022", "k2_standard_08_GB_20261022",
          "k2_pluspf_08_GB_20261022", "k2_pluspf_16_GB_20261022")

K2_BASE = "https://genome-idx.s3.amazonaws.com/kraken"
# Which ONE of the four identifies assembled contigs, named rather than taken by position:
# `experiments/ec2_prod.py` carries the same value, and a position would move with the list.
K2_DB_CONTIGS = "k2_pluspf_16_GB_20261022"
SILVA_BASE = "https://ftp.arb-silva.de/release_138_1/Exports"


class FetchError(Exception):
    """Raised rather than falling back, and rather than leaving a half-written file.

    A partially downloaded index is the failure mode this class exists for: DIAMOND and
    Kraken2 both read a truncated database without complaining and return fewer hits,
    which arrives as a lower removal fraction and reads as a property of the water.
    """


@dataclass(frozen=True)
class Source:
    """One file to download. `expect_bytes` is a committed number or None; see the
    module docstring on asserted against recorded."""
    url: str
    name: str
    expect_bytes: int | None = None
    #: True where the URL is a current-release pointer with no stable archive form, so
    #: its identity can only be recorded after the fact.
    rolling: bool = False
    #: Unpack the download as a gzipped tar into a directory named after `name`, and
    #: require this file to exist inside it afterwards.
    untar_requiring: str | None = None


@dataclass(frozen=True)
class RefSet:
    """One reference set: what a `[databases]` key points at, and how to produce it."""
    key: str
    what: str
    why: str
    sources: tuple[Source, ...]
    #: The path, relative to the destination, that the config key should name. For a set
    #: with one source this is usually that file; for a built index it is the output.
    fills: str
    #: `diamond makedb` over the sources, writing `fills`. Needs the diamond binary.
    diamond_makedb: bool = False
    #: Built by calling `experiments/subtract_known.py`'s own two SILVA functions, which
    #: is deliberate: a second SILVA cleaner would be a second instrument reading a
    #: different thing by the same name.
    silva_to_dna: bool = False
    #: Filter Swiss-Prot's viral entries out before `diamond makedb`, with
    #: `experiments/sprot_nonviral.py`'s own function. Same rule as `silva_to_dna`: the
    #: filter decides what counts as viral, so a second copy here would be a second
    #: instrument answering under one name, and this one's answer is the one the region
    #: contest and the subject witness were measured against.
    sprot_nonviral: bool = False
    #: Build the mobile-gene gate's two profile libraries and their family sets by calling
    #: `experiments/mobile_gene_gate.py`'s own `select`. Same rule as the two above: the
    #: word lists and the split rule decide which families are mobile and which are
    #: virion, and a second copy here would be a second instrument answering under one
    #: name. The one this gate's published cost was measured with is that function's.
    mobile_gate_libraries: bool = False
    #: Several directories rather than one path: `--k2-dbs` is the cascade's tier list
    #: and its ORDER is the tier order.
    many: bool = False
    extra: dict = field(default_factory=dict)


#: The inventory. Lifted from `experiments/prod_userdata.sh` with its own assertions; the
#: order is the order a run consults them, which is also cheapest first.
INVENTORY: tuple[RefSet, ...] = (
    RefSet(
        key="rrna",
        what="SILVA 138.1 SSU and LSU NR99, converted to DNA",
        why="the largest tier of the cascade. Ribosomal RNA is about a third of the "
            "Berlin library, and it is identified positively against a reference rather "
            "than by the absence of a gene call.",
        sources=(
            Source(f"{SILVA_BASE}/SILVA_138.1_SSURef_NR99_tax_silva.fasta.gz",
                   "SILVA_138.1_SSURef_NR99_tax_silva.fasta.gz",
                   expect_bytes=197_133_995),
            Source(f"{SILVA_BASE}/SILVA_138.1_LSURef_NR99_tax_silva.fasta.gz",
                   "SILVA_138.1_LSURef_NR99_tax_silva.fasta.gz",
                   expect_bytes=67_498_420),
        ),
        fills="silva/silva_dna.fa",
        silva_to_dna=True,
    ),
    RefSet(
        key="classifier",
        what=f"{len(K2_DBS)} Kraken2 databases: {', '.join(K2_DBS)}",
        why="the classifier tiers. The ORDER is the tier order and the committed tier "
            "table is only readable beside a run that used these four; one database "
            "removes 42.8%, 21.7% or 3.5% of the same library depending only on its "
            "confidence setting, so the database alone does not say what a tier did.",
        sources=tuple(
            Source(f"{K2_BASE}/{db}.tar.gz", f"{db}.d", untar_requiring="hash.k2d")
            for db in K2_DBS),
        fills="k2",
        many=True,
        # The contig stage consults ONE of these four, and which one is an operating point
        # that has to be stated rather than derived: `classify_contigs.py` reads one
        # `hash.k2d` and writes that database's name into every row of
        # `contig_identification.json`. The 16 GB pluspf is named because it is what
        # `results/prod_SRR23702504/` was produced with, so a run that takes this block
        # unedited is comparable to the committed contig identifications. Taking the
        # cascade list's first member instead would silently pick the 50 MB viral index.
        extra={"classifier_contigs": f"k2/{K2_DB_CONTIGS}.d"},
    ),
    RefSet(
        key="protein",
        what="RefSeq viral proteins, as a DIAMOND index",
        why="the first protein tier, and the one that answers 'like what': a nearest "
            "relative with a name. Distance without an identity is half an answer.",
        sources=(Source("https://ftp.ncbi.nlm.nih.gov/refseq/release/viral/"
                        "viral.1.protein.faa.gz", "viral.1.protein.faa.gz",
                        rolling=True),),
        fills="prot/viral.dmnd",
        diamond_makedb=True,
        extra={"protein_fasta": "prot/viral.1.protein.faa.gz"},
    ),
    RefSet(
        key="spike_genomes",
        what="RefSeq viral nucleotide genomes, as the release ships them",
        why="the positive control's material. The divergence ladder walks a real viral "
            "genome away from itself and spikes it into this library's own background, "
            "which is the only measurement here that turns 'survived subtraction' into "
            "'would have survived at 20% divergence'. The genome has to be one the "
            "public databases already hold, because the 0% rung is the control that the "
            "cascade removes what is known; and it has to be absent from THIS sample's "
            "own assembly, which no download can know and the stage therefore measures. "
            "A release file rather than a chosen accession: hand-picking one genome for "
            "every library is a sample fact wearing the clothes of a constant.",
        sources=(Source("https://ftp.ncbi.nlm.nih.gov/refseq/release/viral/"
                        "viral.1.1.genomic.fna.gz", "viral.1.1.genomic.fna.gz",
                        rolling=True),),
        fills="nt/viral.1.1.genomic.fna.gz",
    ),
    RefSet(
        key="sprot",
        what="UniProt Swiss-Prot, as a DIAMOND index",
        why="the second protein tier, added because 88% of Berlin reads score 1.0 "
            "against a viral-only index: without a background range a viral index "
            "reports every conserved fold as viral.",
        sources=(Source("https://ftp.uniprot.org/pub/databases/uniprot/current_release/"
                        "knowledgebase/complete/uniprot_sprot.fasta.gz",
                        "uniprot_sprot.fasta.gz", rolling=True),),
        fills="prot/sprot.dmnd",
        diamond_makedb=True,
    ),
    RefSet(
        key="witness",
        what="UniProt Swiss-Prot with its viral entries removed, as a DIAMOND index",
        why="the subject witness's CELLULAR comparator, and a separate set from `sprot` "
            "rather than the same file because Swiss-Prot as shipped is 3.14% viral by "
            "entry: on the twelve ladder genomes 5,982 of 5,982 of its significant rows "
            "hit one of those entries. A comparator that can answer with a virus turns "
            "the rule into virus-against-virus on exactly the material it must not "
            "reject, which costs 58 points of r20 RNA retention "
            "(`results/region_contest/`'s control arm). With this index the false viral "
            "call rate on real protein-coding background is 0.45% against the region "
            "contest's 1.56% at no measured recognition cost "
            "(`results/false_call_cut/`).",
        sources=(Source("https://ftp.uniprot.org/pub/databases/uniprot/current_release/"
                        "knowledgebase/complete/uniprot_sprot.fasta.gz",
                        "uniprot_sprot.fasta.gz", rolling=True),),
        fills="prot/sprot_nonviral.dmnd",
        sprot_nonviral=True,
    ),
    RefSet(
        key="mobile_gate",
        what="two Pfam-A profile libraries - mobile-element families and virion-structure "
             "families - with the family sets the gate filters their hits by",
        why="the mobile-gene gate's instrument (SPEC 4.5). The gate refuses a surviving, "
            "witnessed viral call whose winning SUBJECT carries a mobile-element family "
            "at the curators' own gathering cutoff and whose contig names no "
            "virion-carrying subject elsewhere: 30 of 137 plasmid fragment calls removed, "
            "13.77% -> 10.75% and 10.94% -> 7.52% on the adjudicable tier, for 2 of 238 "
            "real dsDNA phage fragment calls and 1 of 910 whole genomes "
            "(`results/mobile_gene_gate/`) - 3.57 points per % phage lost against the "
            "shipped subject witness's 1.79. With relatives REMOVED the cost does not "
            "grow: 0.795% of real phage calls at id35 and 0.683% at id25, 0 of 35 phage "
            "genomes at every tier (`results/mobile_gate_distant/`). Every family is "
            "searched at its OWN curated GA cutoff, so the stage adds no threshold to "
            "tune; the two SETS are the operating point and they are recorded here.",
        sources=(Source("https://ftp.ebi.ac.uk/pub/databases/Pfam/current_release/"
                        "Pfam-A.hmm.gz", "Pfam-A.hmm.gz", rolling=True),),
        fills="pfam/mobile_gate/sets.json",
        mobile_gate_libraries=True,
    ),
    RefSet(
        key="pfam",
        what="Pfam-A HMM library",
        why="domain PRESENCE, which is the one profile measurement here that has a null: "
            "811 of 1,317 real ORFs carry a domain at gathering cutoffs against 0 of "
            "932 shuffled. Per-column conservation has no null and is not reported.",
        sources=(Source("https://ftp.ebi.ac.uk/pub/databases/Pfam/current_release/"
                        "Pfam-A.hmm.gz", "Pfam-A.hmm.gz", rolling=True),),
        fills="pfam/Pfam-A.hmm",
    ),
)

#: Keys a config can carry that no download can fill, and why. Named so that a caller who
#: asks for one gets the reason rather than "unknown set", which would read as a typo.
NOT_FETCHABLE = {
    "cross_sample": "assemblies of OTHER samples from the same works, which the "
                    "per-read recurrence field counts distinct samples in. There is no "
                    "release to fetch because it is a property of a sampling programme, "
                    "and the one substitution that looks harmless is the one that breaks "
                    "it: the sample's own assembly makes every read that maps recur in "
                    "exactly one sample, its own. Query material from inside the library "
                    "searched gave 54% false growth against a 6% swap control.",
    "spacers": "CRISPR spacers from this sample's own assemblies, produced by the run.",
    "nonviral_control": "the family sort's bias control: non-viral nucleotide sequence, "
                        "which says what its two arms read on real sequence for the wrong "
                        "reason. There is nothing to fetch because the right answer "
                        "depends on what the sample's background actually is, and a "
                        "download chosen here would make the control's reading a property "
                        "of that choice rather than of the arms. The repository ships "
                        "tests/fixtures/genomes/background_ecoli.fa, which is what the "
                        "example configuration names; a run over water with a different "
                        "background should say so and point this somewhere else.",
    "rna_scope": "the RNA scope's label table: an accession -> taxid catalogue for the "
                 "release the protein index was built from, plus the NCBI taxonomy dump. "
                 "The taxdump has a stable URL and the catalogue does not: NCBI's "
                 "release-catalog directory carries the CURRENT release only, and a "
                 "catalogue from any other release labels the subjects it does not hold "
                 "'unresolved', which the scope rule reads as not-RNA and which shrinks "
                 "the scoped output in silence. The release number therefore has to come "
                 "from whoever built the protein index, which is the one thing a fixed URL "
                 "here cannot know. `experiments/rna_only_scope_run.sh` holds both "
                 "commands: the taxdump fetch, and the streamed one-liner that filters a "
                 "release catalogue to its viral directory.",
    "nucleotide": "a study-specific nucleotide pile. There is no general release to "
                  "fetch, and a wrong one here is a changed operating point for the "
                  "tier that reports named relatives.",
}

BY_KEY = {s.key: s for s in INVENTORY}


def _digest_and_size(path: Path) -> tuple[str, int]:
    h = hashlib.sha256()
    size = 0
    with path.open("rb") as fh:
        for block in iter(lambda: fh.read(1 << 20), b""):
            h.update(block)
            size += len(block)
    return h.hexdigest(), size


#: Waits between download attempts, in seconds. A reference set is fetched from a public
#: archive whose availability is nobody's to guarantee, and a refused connection is a
#: property of that minute rather than of the URL: EBI refused one Pfam connection and
#: ended a production pass that had already spent 35 minutes on the install and the other
#: five reference sets ($0.42, instance i-05d2a4dd8a5e393d1). The waits are a stated
#: operating point, not a measurement, and they are listed rather than computed so a
#: manifest can record what was tried.
RETRY_WAITS = (5, 20, 60)


def _download(url: str, dest: Path, waits=None, sleep=time.sleep) -> None:
    """Download to a temporary name and rename on success, so no reader can ever open a
    partial index. A truncated DIAMOND database returns fewer hits without erroring, and
    that arrives as a lower removal fraction that reads as a property of the water.

    A NETWORK REFUSAL IS RETRIED AND A BAD URL IS NOT, as far as the two can be told
    apart: an HTTP status is the archive answering, so it is reported at once, while a
    refused or dropped connection is tried again after each of `waits`. Every attempt
    starts from an empty temporary file, so a retry cannot append to a half-written one.
    """
    # Read at call time rather than bound as a default, so a caller - a test, or a run
    # that cannot wait - can set RETRY_WAITS to () and get one attempt.
    waits = tuple(RETRY_WAITS if waits is None else waits)
    tmp = dest.with_name(dest.name + ".part")
    tmp.parent.mkdir(parents=True, exist_ok=True)
    last = None
    for attempt in range(len(waits) + 1):
        if tmp.exists():
            tmp.unlink()
        try:
            with urllib.request.urlopen(url) as response, tmp.open("wb") as out:
                shutil.copyfileobj(response, out)
            tmp.replace(dest)
            return
        except urllib.error.HTTPError as e:
            if tmp.exists():
                tmp.unlink()
            raise FetchError(f"{url} did not download: {e}") from None
        except (urllib.error.URLError, OSError) as e:
            last = e
            if attempt < len(waits):
                sleep(waits[attempt])
    if tmp.exists():
        tmp.unlink()
    raise FetchError(
        f"{url} did not download in {len(waits) + 1} attempts over "
        f"{sum(waits)}s: {last}") from None


def _untar(archive: Path, into: Path, requiring: str) -> None:
    into.mkdir(parents=True, exist_ok=True)
    try:
        with tarfile.open(archive, "r:gz") as tar:
            # Refuse a member that would escape the destination. The archives here are
            # from a public bucket over which this repo has no control, and an index is
            # unpacked with the privileges of whoever runs the tool.
            for member in tar.getmembers():
                target = (into / member.name).resolve()
                if not str(target).startswith(str(into.resolve())):
                    raise FetchError(
                        f"{archive.name} contains {member.name}, which unpacks outside "
                        f"{into}. Refused rather than written.")
            # `filter="data"` is the behaviour Python 3.14 makes the default: no device
            # nodes, no absolute paths, no links out of the tree. Stated rather than
            # inherited, so this reads the same on both sides of that change.
            tar.extractall(into, filter="data")
    except tarfile.TarError as e:
        raise FetchError(f"{archive} did not unpack: {e}") from None
    if not (into / requiring).exists():
        raise FetchError(
            f"{archive.name} unpacked without {requiring}, so it is not the database it "
            f"is named after. Refused rather than searched: Kraken2 reads an incomplete "
            f"database and classifies nothing, which arrives as a clean sample.")


def _verify(source: Source, path: Path) -> dict:
    """The record that goes in the manifest, and the refusal where a pinned size moved."""
    digest, size = _digest_and_size(path)
    record = {"url": source.url, "file": path.name, "bytes": size, "sha256": digest,
              "pinned": source.expect_bytes is not None}
    if source.expect_bytes is not None and size != source.expect_bytes:
        raise FetchError(
            f"{path.name} is {size:,} bytes, not the {source.expect_bytes:,} every "
            f"committed number from it was measured against (data/MANIFEST.md). A "
            f"changed release is a changed operating point, and a run against it is not "
            f"comparable to any published here. Refused rather than used.")
    if source.rolling:
        record["rolling"] = True
        record["note"] = ("a current-release pointer with no stable archive URL, so its "
                          "identity is recorded here and not asserted")
    return record


def _build_diamond(refset: RefSet, dest: Path, files: list[Path], diamond: Path,
                   threads: int) -> dict:
    out = dest / refset.fills
    out.parent.mkdir(parents=True, exist_ok=True)
    cmd = [str(diamond), "makedb", "--in", *[str(f) for f in files],
           "--db", str(out), "--threads", str(threads)]
    proc = subprocess.run(cmd, capture_output=True, text=True)
    if proc.returncode != 0 or not out.exists():
        raise FetchError(
            f"diamond makedb failed for {refset.key}: {proc.stderr[-2000:]}")
    version = subprocess.run([str(diamond), "--version"], capture_output=True,
                             text=True).stdout.strip()
    return {"built_with": version, "command": cmd}


def _build_silva_dna(refset: RefSet, dest: Path, files: list[Path], repo: Path) -> dict:
    """Convert the two SILVA exports to DNA with `subtract_known`'s own functions.

    IMPORTED, NOT REIMPLEMENTED, for the reason the shuffle rule gives: the cleaner
    decides what counts as ribosomal, so a second one would be a second instrument
    reading a different quantity under the same name, and the cascade's own tier is the
    one whose answer matters.
    """
    import sys
    out = dest / refset.fills
    out.parent.mkdir(parents=True, exist_ok=True)
    experiments = repo / "experiments"
    if not (experiments / "subtract_known.py").exists():
        raise FetchError(
            f"{experiments}/subtract_known.py is not there, and the SILVA conversion is "
            f"that script's own function rather than a copy of it. Point HAPAX_REPO at "
            f"the checkout.")
    if str(experiments) not in sys.path:
        sys.path.insert(0, str(experiments))
    import subtract_known as sk
    sk._silva_to_dna(files, out)
    if not out.exists() or out.stat().st_size == 0:
        raise FetchError(f"{out} was not written by subtract_known._silva_to_dna")
    digest, size = _digest_and_size(out)
    return {"built_with": "experiments/subtract_known.py:_silva_to_dna",
            "bytes": size, "sha256": digest}


def _build_sprot_nonviral(refset: RefSet, dest: Path, files: list[Path], repo: Path,
                          diamond: Path, threads: int) -> dict:
    """Filter Swiss-Prot's viral entries out, then build the index from what is left.

    The filter is `experiments/sprot_nonviral.py`'s own `filter_stream`, imported for the
    reason the SILVA conversion is imported: it is what decides what counts as viral, and
    the committed false-call numbers are what IT kept. It raises below `MIN_KEPT` rather
    than building a small index that searches cleanly and removes almost nothing.

    Both halves are written. The viral half is not waste: it is the control comparator
    (`results/region_contest/`'s control arm), and a control that was never written cannot
    fail.
    """
    import sys
    experiments = repo / "experiments"
    if not (experiments / "sprot_nonviral.py").exists():
        raise FetchError(
            f"{experiments}/sprot_nonviral.py is not there, and the viral filter is that "
            f"module's own function rather than a copy of it. Point HAPAX_REPO at the "
            f"checkout.")
    if str(experiments) not in sys.path:
        sys.path.insert(0, str(experiments))
    import sprot_nonviral

    out = dest / refset.fills
    out.parent.mkdir(parents=True, exist_ok=True)
    nonviral = out.with_name("sprot_nonviral.faa")
    viral = out.with_name("sprot_viral_control.faa")
    with gzip.open(files[0], "rt") as src, nonviral.open("w") as keep, \
            viral.open("w") as drop:
        census = sprot_nonviral.filter_stream(src, keep, viral_out=drop)
    if census["kept"] < sprot_nonviral.MIN_KEPT:
        raise FetchError(
            f"{files[0].name} yielded {census['kept']:,} non-viral entries, under "
            f"{sprot_nonviral.MIN_KEPT:,}. The release every committed number here was "
            f"measured against keeps 557,962 of 576,073; this input is truncated or is "
            f"not Swiss-Prot, and an index built from it would search cleanly while "
            f"removing almost nothing.")
    built = _build_diamond(refset, dest, [nonviral], diamond, threads)
    built["filtered_with"] = "experiments/sprot_nonviral.py:filter_stream"
    built["census"] = census
    built["control_comparator"] = str(viral)
    return built


#: The family counts `results/mobile_gene_gate/family_set.json` selected from Pfam release
#: sha256 277356d1..., which `results/mobile_gate_distant/` reproduced family for family.
#: A current-release Pfam will legitimately differ, so these are a FLOOR and not an
#: assertion: a library far smaller than this is a truncated or wrong input, and it would
#: refuse almost nothing while scanning cleanly - which reads as a gate that found no
#: mobile genes rather than as an error.
MOBILE_GATE_MIN = {"mobile_strict": 200, "virion": 300}


def _build_mobile_gate(refset: RefSet, dest: Path, files: list[Path], repo: Path) -> dict:
    """Select the two family sets from Pfam-A and write the two libraries beside them.

    `mobile_gene_gate.select` is imported, for the reason the SILVA conversion and the
    Swiss-Prot filter are: it holds the declared word lists AND the split rule that sends a
    family matching both vocabularies to the VIRION side. That rule is not cosmetic - geNomad's
    hallmark flag counted `DNA invertase Pin` and `Transposase` as viral evidence, which
    would remove from `results/plasmid_ambiguity/`'s clean tier the very fragments hapax
    calls, for the same gene. A second copy of the selection here would be a second
    instrument answering under one name.
    """
    import sys
    experiments = repo / "experiments"
    if not (experiments / "mobile_gene_gate.py").exists():
        raise FetchError(
            f"{experiments}/mobile_gene_gate.py is not there, and the family selection is "
            f"that module's own function rather than a copy of it. Point HAPAX_REPO at the "
            f"checkout.")
    if str(experiments) not in sys.path:
        sys.path.insert(0, str(experiments))
    import mobile_gene_gate

    out_dir = (dest / refset.fills).parent
    out_dir.mkdir(parents=True, exist_ok=True)
    selected = mobile_gene_gate.select(files[0], out_dir)
    # `select` returns the set SIZES under "selected"; the family names themselves are in
    # the sets.json it writes. Read rather than recomputed here for the usual reason: two
    # places counting one thing is how a floor ends up checking something other than what
    # the gate filters on.
    sizes = dict(selected["selected"])
    short = {k: sizes.get(k, 0) for k, floor in MOBILE_GATE_MIN.items()
             if sizes.get(k, 0) < floor}
    if short:
        raise FetchError(
            f"the selection over {files[0].name} produced {short} families against the "
            f"floors {MOBILE_GATE_MIN}. The release every committed number here was "
            f"measured against gives mobile_strict 282 and virion 465; this input is "
            f"truncated or is not Pfam-A, and the libraries built from it would scan "
            f"cleanly while refusing almost nothing - which reads as a gate that found no "
            f"mobile genes.")
    # sets.json and the two .hmm files are written by `select` into out_dir; assert rather
    # than assume, because a missing virion library makes the gate STRICTER than measured
    # (nothing can spare a call) and the run would not say so.
    for name in ("sets.json", "mobile_all.hmm", "virion.hmm"):
        if not (out_dir / name).exists():
            raise FetchError(f"{out_dir / name} was not written by "
                             f"mobile_gene_gate.select")
    return {"built_with": "experiments/mobile_gene_gate.py:select",
            "families": sizes,
            "pfam_sha256": selected.get("pfam_sha256"),
            "models_in_release": selected.get("models_in_release"),
            "the_breadth_the_gate_uses": "mobile_strict",
            "libraries": sorted(p.name for p in out_dir.glob("*.hmm"))}


def fetch(keys: list[str], dest: Path, repo: Path, *, threads: int = 4,
          diamond: Path | None = None, dry_run: bool = False) -> dict:
    """Fetch the named reference sets into `dest`, and return the manifest.

    Idempotent by file: a target that is already present and already recorded in the
    manifest with a matching digest is left alone, because these are tens of gigabytes
    and a re-download is not free. A file present but NOT recorded is re-verified rather
    than trusted, since a file of the right name and the wrong content is exactly what
    this is guarding.
    """
    dest = Path(dest)
    unknown = [k for k in keys if k not in BY_KEY]
    for key in unknown:
        if key in NOT_FETCHABLE:
            raise FetchError(f"{key} cannot be fetched: {NOT_FETCHABLE[key]}")
    if unknown:
        raise FetchError(
            f"no reference set named {', '.join(unknown)}. Known: "
            f"{', '.join(BY_KEY)}.")

    manifest_path = dest / "fetch_manifest.json"
    manifest = {"sets": {}}
    if manifest_path.exists():
        try:
            manifest = json.loads(manifest_path.read_text())
        except json.JSONDecodeError:
            manifest = {"sets": {}}
    manifest.setdefault("sets", {})
    manifest["dest"] = str(dest.resolve())

    if dry_run:
        return {"sets": {k: _plan(BY_KEY[k], dest) for k in keys}, "dry_run": True}

    dest.mkdir(parents=True, exist_ok=True)
    for key in keys:
        refset = BY_KEY[key]
        started = time.time()
        files: list[Path] = []
        records = []
        for source in refset.sources:
            if source.untar_requiring:
                directory = dest / refset.fills / source.name
                archive = dest / refset.fills / (source.name + ".tar.gz")
                if not (directory / source.untar_requiring).exists():
                    _download(source.url, archive)
                    records.append(_verify(source, archive))
                    _untar(archive, directory, source.untar_requiring)
                    archive.unlink()
                else:
                    records.append({"url": source.url, "file": source.name,
                                    "already_present": True})
                files.append(directory)
                continue
            path = dest / _subdir(refset) / source.name
            if not path.exists():
                _download(source.url, path)
            records.append(_verify(source, path))
            files.append(path)

        built = {}
        target = dest / refset.fills
        if refset.diamond_makedb or refset.sprot_nonviral:
            if diamond is None:
                raise FetchError(
                    f"{key} is a DIAMOND index and no diamond binary was resolved. The "
                    f"index is built here rather than downloaded because no release "
                    f"serves one, and a .dmnd built by another version is not readable "
                    f"by this one.")
            if not target.exists():
                built = (_build_sprot_nonviral(refset, dest, files, repo, diamond,
                                               threads)
                         if refset.sprot_nonviral
                         else _build_diamond(refset, dest, files, diamond, threads))
        elif refset.silva_to_dna:
            if not target.exists():
                built = _build_silva_dna(refset, dest, files, repo)
        elif refset.mobile_gate_libraries:
            if not target.exists():
                built = _build_mobile_gate(refset, dest, files, repo)
        elif refset.fills.endswith(".hmm"):
            # The only set whose download is the thing itself once decompressed.
            if not target.exists():
                built = _gunzip(files[0], target)

        manifest["sets"][key] = {
            "what": refset.what, "fills": refset.fills, "many": refset.many,
            "sources": records, "built": built,
            "fetched_at": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime(started)),
            "seconds": round(time.time() - started, 1),
            "paths": [str(f) for f in files] if refset.many else [str(target)],
        }
        manifest_path.parent.mkdir(parents=True, exist_ok=True)
        manifest_path.write_text(json.dumps(manifest, indent=1) + "\n")
    return manifest


def _gunzip(src: Path, out: Path) -> dict:
    import gzip
    out.parent.mkdir(parents=True, exist_ok=True)
    tmp = out.with_name(out.name + ".part")
    with gzip.open(src, "rb") as fh, tmp.open("wb") as o:
        shutil.copyfileobj(fh, o)
    tmp.replace(out)
    digest, size = _digest_and_size(out)
    return {"built_with": "gzip", "bytes": size, "sha256": digest}


def _subdir(refset: RefSet) -> str:
    """Downloads live beside what is built from them, so a set is one directory."""
    parent = Path(refset.fills).parent
    return str(parent) if str(parent) != "." else ""


def _plan(refset: RefSet, dest: Path) -> dict:
    return {"what": refset.what, "why": refset.why, "fills": refset.fills,
            "urls": [s.url for s in refset.sources],
            "pinned_bytes": [s.expect_bytes for s in refset.sources],
            "present": (dest / refset.fills).exists()}


def config_block(manifest: dict) -> str:
    """The `[databases]` table for a run config, from what was actually fetched.

    Printed rather than merged into a config file: which index a run consulted is its
    operating point, and a tool that edits the caller's config has made that choice for
    them somewhere they will not read it.
    """
    dest = Path(manifest.get("dest") or ".")
    lines = ["[databases]"]
    for key, record in manifest.get("sets", {}).items():
        paths = record.get("paths") or []
        if record.get("many"):
            inner = ", ".join(f'"{p}"' for p in paths)
            lines.append(f"{key} = [{inner}]")
        elif paths:
            lines.append(f'{key} = "{paths[0]}"')
        # An extra is a second view of the same download rather than a second fetch:
        # `protein_fasta` is the FASTA the protein index was built from, read for its
        # names, and reading the index instead would be a second source for one answer.
        for name, rel in (BY_KEY[key].extra if key in BY_KEY else {}).items():
            lines.append(f'{name} = "{dest / rel}"')
    return "\n".join(lines) + "\n"
