"""The enrichment stages, run by the package. PLAN.md step 6, plus the family sort.

WHAT THESE ARE, AND WHY THEY ARE NOT THE OTHER THREE. (Three when this was written; the
family sort was added to the same list because it refuses in the same way and for the same
kind of reason - a database the cascade does not need.) Writing the registry's declarations
down found six files the report reads that no stage wrote. Three of them -
`public_health_profile_s*.json`, `known_strain_divergence_s*.json`, `ranking.json` - were
sections rendering a census of an absent file, and are ordinary stages now: on real water
that page told its reader something was missing from their sample when what was missing
was a stage of ours.

These three are different and the difference decides what the report does. The sections
that read them render WITHOUT them and say what that costs: the distance panel ranks on
the whole-contig best hit rather than on the conserved gene, and the subject table shows
an accession where it could show an organism. So they are declared optional, with the
consequence of each absence stated, and a run that cannot produce them produces a report
that says so rather than refusing.

Calling an enrichment a hole would make every run without a Pfam library refuse. Calling a
hole an enrichment is what the page was doing when a run with three empty sections built
cleanly. Both are wrong, and only a declaration can tell them apart.

WHY A STAGE REFUSES SOFTLY HERE AND NOWHERE ELSE. Each of these needs a database the
cascade does not: the per-gene workup needs a Pfam HMM library and a Swiss-Prot protein
index, and the name map needs the FASTA the protein index was built from rather than the
index itself. A run given none of those is a legitimate run of a tool whose job is the
cascade, so the absence is RECORDED - what was missing, what the page shows instead -
rather than raised. The record is the difference between this and a fallback.
"""
from __future__ import annotations

import json
from pathlib import Path

from . import scripts, tools
from .config import Config


#: The structural sort's bit threshold and where it was fitted. It is a constant here
#: rather than a flag with a default because it is NOT a fact about this library -- it is a
#: fact about the benchmark that fitted it, and the same number is right for any library
#: this stage is pointed at. The matching rule from `library_facts` still applies in the
#: other direction: a value that IS a property of one sequencing run never has a default,
#: and this is not one.
#:
#: 94.85 bits is `tdi_sprof` at a matched 1e-3 false-positive rate over 2,673,642
#: known non-homologues, with HMMER's filter cascade off for every arm. Changing it means
#: re-running cognate's benchmark, which is what `--threshold-from` records.
STRUCTURE_BITS = 94.85364532470705
STRUCTURE_BITS_FROM = (
    "ramics/cognate PR 12, runs/deep_families/report_sprof_nofilt/operating_points.csv, "
    "arm tdi_sprof at fpr=1e-3 over 1,803 SCOPe ASTRAL-40 superfamily-holdout splits, "
    "filters off"
)


def _attempt(repo: Path, name: str, args: list, stage: str, needs: list[str]) -> dict:
    """Run one enrichment, recording the outcome either way."""
    absent = [n for n in needs if not Path(n).exists()]
    if absent:
        return {"stage": stage, "status": "skipped",
                "reason": f"these are not staged on this machine: {', '.join(absent)}"}
    proc, code = scripts.run(repo, name, args)
    if proc.returncode != 0:
        return {"stage": stage, "status": "failed",
                "reason": (proc.stderr or proc.stdout)[-1500:], **code}
    return {"stage": stage, "status": "ok", **code}


def enrich(cfg: Config, out: Path, repo: Path, seed: int,
           reads: tuple[Path, Path | None]) -> list[dict]:
    """Run the three, in their declared order, and write what happened.

    The order is the registry's: the architecture call reads the per-gene workup, so it is
    absent wherever the workup is, and recording that explicitly is why it is attempted
    rather than skipped on inspection.
    """
    # THE READS THE RUN ACTUALLY READ, resolved once by the caller. `cfg.inputs["r1"]`
    # is not that: the command line may name the FASTQs instead, which is how the CI
    # fixture runs, and a config with no [inputs] r1 then raised a KeyError here after
    # every stage. One resolution, passed in, is the same rule as the binaries.
    records: list[dict] = []
    # THE TAXA STAGE'S OUTPUT, not `strains.json`. Two files in one run directory answer
    # to the word strains: the `strains` stage writes a read-level table of SUBJECTS, and
    # `known_strain_divergence.py` writes the per-CONTIG table of identities this script's
    # `--strains` documents and its `pick_contigs` reads under a `taxa` key. The read-level
    # table has no such key, so selection returned nothing, the ORF file was empty, and
    # DIAMOND exited 1 on a blank query 11 stages into a paid run - reported as `0
    # divergent contigs, 0 near-reference controls`, which reads like a property of the
    # water and was a property of the filename.
    strains = out / f"known_strain_divergence_s{seed}.json"
    workup = out / f"divergent_contig_workup_s{seed}.json"

    pfam = cfg.databases.get("pfam")
    sprot = cfg.databases.get("sprot")
    contigs = None
    prepared = out / "prepared.json"
    if prepared.exists():
        contigs = json.loads(prepared.read_text()).get("assembly")

    if not (pfam and sprot):
        records.append({
            "stage": "workup", "status": "skipped",
            "reason": "the per-gene workup needs a Pfam HMM library and a Swiss-Prot "
                      "protein index; neither pfam nor sprot is named under [databases]"})
    else:
        records.append(_attempt(
            repo, "divergent_contig_workup.py", ["--seed", seed,
             "--strains", strains, "--contigs", contigs or "",
             "--pfam", pfam, "--dmnd-sprot", sprot,
             "--dmnd", cfg.database("protein"), "--threads", cfg.threads,
             # Always passed, never left to the script's default, which is the layout of
             # one container written where a parameter goes: `/home/user/tools/diamond`.
             # On an instance that is not there, and the workup failed with a
             # FileNotFoundError 11 stages into a paid run. Same rule as prepare.split.
             "--diamond-bin", tools.resolve(cfg, "diamond"),
             # THE READS AND THE TRIM, because this script maps the selected contigs back
             # to the library and its own defaults are the discriminating dataset's FASTQ
             # paths. The driver guards its own stages against exactly this with two
             # tables (LIBRARY_AWARE and SAMPLE_SPECIFIC) asserted against the scripts'
             # source; the package runs this script and inherited neither, so seed 1 of
             # an unseen library called 76 genes, searched them, and then opened
             # `data/berlin/SRR23973193_1.fastq.gz`. `--library` goes with them so that
             # library_facts.resolve_args can check the paths against the accession
             # rather than filling a fact from whichever library its default names.
             # A trim that was NOT stated is left out rather than passed as the word
             # None: the script then resolves it from the library registry, which raises
             # for a library it does not know. Stating it is the override, and the
             # absence is the question, never a value.
             "--library", cfg.label,
             "--r1", reads[0], *(["--r2", reads[1]] if reads[1] else []),
             *(["--trim-r2", cfg.fact("trim_r2")]
               if cfg.fact("trim_r2") is not None else []),
             # THE WHOLE LIBRARY, which is what `--map-limit 0` means. Bounding it to
             # the first 200,000 mates to save half an hour per seed was measured and
             # withdrawn: the divergent arm is low-abundance by construction, so 1.7% of
             # the library mapped no read at all and every one of the 45 contigs came
             # back at depth 0.0. The page's figure drops a contig below depth 1, so the
             # panel's headline counted 34 assembled viruses above a figure saying no
             # contig was left to draw. A read-support field computed from a sample that
             # cannot contain the reads is not a cheaper measurement, it is a different
             # one that reads zero.
             "--map-limit", 0,
             # A file, and a work directory beside it: this script writes the path it is
             # given rather than a name of its own inside it, and `--work` is required.
             "--work", out / "work" / "workup",
             "--out", out / f"divergent_contig_workup_s{seed}.json"],
            "workup", [str(strains), str(pfam), str(sprot)]))

    if workup.exists():
        records.append(_attempt(
            repo, "architecture_call.py", ["--seed", seed,
             "--scored", workup, "--out", out / f"architecture_s{seed}.json"],
            "architecture", [str(workup)]))
    else:
        records.append({"stage": "architecture", "status": "skipped",
                        "reason": "it reads the per-gene workup, which this run has not "
                                  "produced"})

    # THE FAMILY SORT. It is here rather than in the driver for the same reason the other
    # three are: it needs databases the cascade does not, so a run without them is a
    # legitimate run of a tool whose job is the cascade and the absence is RECORDED
    # instead of raised.
    #
    # It reads the UNIDENTIFIED pile and not the assembly. That is the whole point of the
    # stage - the contigs that assembled and could not be identified are what it sorts -
    # and passing `assembly` here would hand it the identified contigs too, which would
    # read as a far higher placement rate for a reason that is a property of the input.
    # Same shape as the `strains`/`taxa` filename confusion above, so it is named here.
    unidentified = None
    if prepared.exists():
        unidentified = json.loads(prepared.read_text()).get("unidentified_contigs")
    nonviral = cfg.databases.get("nonviral_control")
    if not (pfam and cfg.databases.get("protein_fasta")):
        records.append({
            "stage": "families", "status": "skipped",
            "reason": "the family sort needs a Pfam HMM library and the protein FASTA "
                      "the viral index was built from; pfam or protein_fasta is not "
                      "named under [databases]. It searches the FASTA rather than the "
                      ".dmnd because its pairwise arm needs each subject's published "
                      "title, which an index does not carry."})
    elif not unidentified:
        records.append({
            "stage": "families", "status": "skipped",
            "reason": "prepared.json names no unidentified_contigs, so there is no pile "
                      "to sort. Sorting the whole assembly instead would report a "
                      "placement rate that is a property of the input."})
    else:
        records.append(_attempt(
            repo, "family_sort.py", ["--seed", seed,
             "--contigs", unidentified,
             "--pfam", pfam,
             "--viral-proteins", cfg.databases["protein_fasta"],
             # Passed only where the config states it. A default here would be a control
             # whose answer is a property of whatever file was lying around, and the
             # script records the arm as not run with the reason when it is absent.
             *(["--nonviral", nonviral] if nonviral else []),
             "--threads", cfg.threads,
             "--work", out / "work" / "family_sort",
             "--table", out / f"family_calls_s{seed}.tsv",
             "--out", out / f"family_sort_s{seed}.json"],
            "families",
            [str(unidentified), str(pfam), str(cfg.databases["protein_fasta"])]))

    # THE STRUCTURAL SORT. After the family sort and on its residue, which is why it is
    # keyed off the call table that stage writes rather than off the contigs: the
    # population is "the genes neither of its arms placed", and that is a fact about that
    # table. Pointing it at the contigs instead would run it on the whole pile and report
    # a placement rate that is a property of the input, the same trap named above.
    scop = cfg.databases.get("scop_tokens")
    scop_sccs = cfg.databases.get("scop_sccs")
    prostt5 = cfg.databases.get("prostt5")
    calls = out / f"family_calls_s{seed}.tsv"
    if not (scop and scop_sccs and prostt5):
        records.append({
            "stage": "structures", "status": "skipped",
            "reason": "the structural sort needs a SCOPe 3Di token corpus and ProstT5 "
                      "weights plus the classification that groups the corpus into "
                      "superfamilies; scop_tokens, scop_sccs or prostt5 is not named "
                      "under [databases]. "
                      "Its library is built from token strings rather than from "
                      "coordinates, which is what lets it run on a machine that holds "
                      "no structures."})
    elif not calls.exists():
        records.append({
            "stage": "structures", "status": "skipped",
            "reason": f"{calls.name} does not exist, so the family sort did not run and "
                      "there is no residue to sort. The population this stage reports on "
                      "is defined by that table, not by the contig file."})
    elif not unidentified:
        records.append({
            "stage": "structures", "status": "skipped",
            "reason": "prepared.json names no unidentified_contigs, so the genes the "
                      "call table names cannot be recalled from the contigs they came "
                      "from, and this stage refuses rather than scoring a different "
                      "protein under the same ORF id."})
    else:
        records.append(_attempt(
            repo, "structure_sort.py", ["--seed", seed,
             "--calls", calls,
             "--contigs", unidentified,
             "--scop-tokens", scop,
             "--scop-sccs", scop_sccs,
             "--prostt5", prostt5,
             # Fitted in ramics/cognate on the shared deep-family benchmark at a matched
             # 1e-3 false-positive rate, and recorded with the run that fitted it because
             # a threshold without its provenance is a number nobody can check. There is
             # no labelled negative among these genes to fit one on here.
             "--threshold", STRUCTURE_BITS,
             "--threshold-from", STRUCTURE_BITS_FROM,
             # Resolved here rather than taken from PATH, so the run's foldseek is the
             # one its config names. The pin matters: TOOLS.md records that 9-427df8a
             # segfaults loading the f16 ProstT5 weights this account holds and
             # 10-941cd33 reads them.
             *(["--foldseek", cfg.tools["foldseek"]]
               if cfg.tools.get("foldseek") else []),
             "--threads", cfg.threads,
             "--work", out / "work" / "structure_sort",
             "--table", calls.parent / f"structure_calls_s{seed}.tsv",
             "--out", out / f"structure_sort_s{seed}.json"],
            "structures",
            [str(calls), str(unidentified), str(scop), str(scop_sccs),
             str(prostt5)]))

    # The name map reads the FASTA the protein index was BUILT FROM, not the index: a
    # second source for the same names could disagree with the index the search used, and
    # a label that does not come from the searched database is a label nobody can check.
    sources = cfg.databases.get("protein_fasta")
    if not sources:
        records.append({"stage": "names", "status": "skipped",
                        "reason": "no protein_fasta under [databases]: the name map is "
                                  "read from the FASTA the protein index was built from, "
                                  "and a run given only the index cannot have it"})
    else:
        records.append(_attempt(
            repo, "subject_names.py", [out,
             "--sources", sources, "--out", out / "subject_names.json"],
            "names", [str(sources)]))

    (out / "enrichments.json").write_text(json.dumps({
        "what_this_is": "the enrichment stages, which the sections that read them render "
                        "without. An absence here is recorded with what the page shows "
                        "instead; it is not a hole in the report.",
        "seed": seed,
        "stages": records,
    }, indent=1) + "\n")
    return records
