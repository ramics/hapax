# External tools

The binaries hapax drives. None is pip-installable, so none is in `requirements.txt`; the
Python side is there. **The test suite needs none of these**: `tests/` replaces Kraken2 and
DIAMOND with stubs written into a temp directory, because what it tests is whether a stage
refuses and what it records, not the numbers. A fresh container runs the suite green with
`pip install -r requirements.txt` alone.

A run needs them. `hapax.py run` checks every input, index and tool before it starts and
refuses with exit status 2 if one is missing, so a missing binary is found in seconds, not
at the stage that needs it.

**Where they come from, since 2026-11-23.** Kraken2, MEGAHIT and minimap2 used to exist
only as bare paths into somebody's staging directory (`$S/k2pkg/root/share/...` appears in
nine scripts) with nothing in the repo that built them, so a production run on a new
machine could not be started by reading this repo. `experiments/prod_userdata.sh` stages
all three from pinned sources and proves each one runs before anything expensive starts.

## Pinned, and why

A version is **pinned** where a committed number depends on it or where an earlier version
has failed. Moving a pin is a provenance change: re-run what it describes.

| Tool | Version | Pinned in | Used by | Why this version |
|---|---|---|---|---|
| foldseek | **10-941cd33 or later** (but the committed `results/structure_sort/` was produced by **9-427df8a**; see the note under this table) | `ec2_reach.py` `FOLDSEEK_VERSION` | `reach_arms.py` structure arm | **9-427df8a segfaults** loading the f16 ProstT5 gguf (it reads only `model.gguf` / `model.safetensors`); 10-941cd33 reads `prostt5-f16.gguf` and writes 3Di on CPU. Cost four EC2 runs. See the comment at the pin. |
| DIAMOND | 2.1.10 | `ec2_reach.py` `DIAMOND_VERSION` | the protein tier of `subtract_known.py` and 20 other scripts | Every timing in `results/diamond_scaling/` was measured with it, and it is the production search. Five older manifests record 2.1.9. |
| BLAST+ | 2.17.0 | `ec2_reach.py` `BLAST_VERSION` | `blastn`: `holdout_*`, `bigindex_search.py`; `blastp`: `reach_arms.py`, `divergent_contig_workup.py`; `makeblastdb`: `holdout_indexes.py` | Recorded in 14 manifests. |
| HMMER | 3.4 | `ec2_reach.py` `HMMER_VERSION` | `hmmsearch`, `jackhmmer` arms of `reach_arms.py` | Recorded in 9 manifests. Separate from `pyhmmer` in `requirements.txt`. |
| HH-suite | 3.3.0 | `ec2_reach.py` `HHSUITE_VERSION` | `hhsearch` arm of `reach_arms.py` | Recorded in 8 manifests; searched against `pfamA_35.0` (`HH_PFAM_URL`). |
| Kraken2 | 2.17.2 | default `--classify-bin` path in `subtract_known.py` and 8 other scripts | Kraken2 tiers of the cascade | The cascade calls the `classify` binary directly, not the `kraken2` wrapper, so `--classify-bin` points inside the package. Database is part of the operating point: manifests record `k2_viral_20210517.d`, `k2_pluspf08`, `k2_pluspf16`. |
| Kraken2 | 2.17.2 | `ec2_prod.py` `KRAKEN2_URL` | staged by `prod_userdata.sh` | The same version, now with a source: `conda.anaconda.org/bioconda/linux-64/kraken2-2.17.2-pl5321h3be2455_0.conda`, extracted under `k2pkg/root` so the path matches the one nine scripts already name. The `classify` binary links only against system libraries on Amazon Linux 2023, and the instance proves it runs before staging 33 GB of databases. |
| MEGAHIT | 1.2.9 | `ec2_prod.py` `MEGAHIT_URL` | `path_settings.py`, `residue_assembly.py`, `pair_ladder.py` | `bioconda/linux-64/megahit-1.2.9-haf24da9_8.tar.bz2`. Moved from "recorded, not pinned" to pinned when it became a committed download: every assembly in this repo records v1.2.9 and an assembly is not re-run cheaply. |
| minimap2 | 2.31 | `ec2_prod.py` `MINIMAP2_URL` | `path_settings.py` `--minimap2`, `truth_panel.py` | `bioconda/linux-64/minimap2-2.31-h118bc1c_0.conda`, the same release as `mappy` 2.31 in `requirements.txt`, so the binary and the library side of the cascade are one version. |
| Node.js | 22 | `environment.yml`, `.github/workflows/end_to_end.yml` | `experiments/make_web.py`'s render check | The page is one HTML file with its data inlined, and the check that it DREW is a browser loading it. A section can resolve from its file and render nothing, which no file test can see. |
| Playwright (node) | 1.49.1 | `.github/workflows/end_to_end.yml` | the same render check | Installed with its chromium in the end-to-end job. Without the module the check returns nothing and the build records that it did not run, so the job would pass while asserting less than it appears to. Separate from `playwright` in `requirements.txt`, which nothing in the report path uses. |


## Benchmarked against — the published virus identifiers

Installed only to be measured in `results/opensource_bench/`. Nothing in the pipeline calls
them, so they are pinned here by what was run rather than by a path in a script. **Each
tool's database and its own flags are the operating point**, and the benchmark's whole
finding is that the flags dominate: a version without its database and its length floor or
marker set is not a pin.

| Tool | Pinned | Database | Notes |
|---|---|---|---|
| geNomad | 1.9.0 (the bioconda build reports 1.9.9), `python=3.11` pinned | 1.7, 1.4 GB, `genomad_db.index` `sha256 0a34d3ec…` on all three machines | A bare `genomad` solve on python 3.13 silently resolves to **1.1.0**, two years old. **The full 227,897-profile index DOES run in 15 GB, with `genomad annotate --splits 8`** — measured by `results/dna_arm/` on a 49 MB query, ~6 GB resident, one `prefilter_db_tmp` per split, 7 minutes. What does not work is mmseqs's own `--split`, because mmseqs does not split a profile TARGET. geNomad's `--splits` is a different flag and its own help says only *"split the data for the MMseqs2 search"* without saying which side, so this repo should not claim either: what is MEASURED is that it reaches the same memory ceiling from somewhere else, N prefilter passes at a time. An earlier version of this row said it splits the query; that was inferred, not read. At `annotate -s 7.5`, where the candidate set is wider, 8 is not enough and **48** completes. The earlier note that the index "does not allocate in 15 GB" was about the first flag and is corrected here. `--use-minimal-db` (42,098 profiles) remains a column of its own and costs **40 points of r20 RNA retention** (44% against 84%, `results/dna_arm/`), so a reduced-set number is emphatically not the tool's own. Both exist only on `genomad annotate`, not on `end-to-end`, so either forces the six modules by hand. |
| geNomad's sensitivity knob | as above | as above | **`annotate -s 7.5` is refused in 15 GB at either marker set**: mmseqs asks for 26.8 GB and is OOM-killed at 13.6 GB resident, on a 1.3 MB query as readily as a 49 MB one, so it is the target index and `--splits` cannot help. **And the failure writes a complete-looking result**: `find-proviruses` and `marker-classification` log "genes.tsv was not found" and exit, the four modules after them run, and `summary` prints "Using scores from nn-classification. Gene-based filters will not be applied" and reports 1,098 viruses from the neural network alone. Indistinguishable from a real run unless the module logs are read. What caught it was `opensource_bench_report.parse_genomad` refusing for want of an aggregated table — the argument for a parser that raises rather than returning an empty frame. |
| geNomad's `find-proviruses` output | as above | as above | It writes a SECOND aggregated table, `*_provirus_aggregated_classification.tsv`, one row per excised region rather than per input sequence, on any arm where it excises a provirus. `parse_genomad`'s "expected one aggregated table" check therefore fires on any panel with a tailed phage in it — never on `results/bench_matched/`'s, 9 of whose 12 genomes are RNA. Excluded by name, with the check kept: counting region rows as the `scored` census would inflate the denominator with regions instead of sequences. |
| VirSorter2 | 2.2.2, `python=3.8`, `scikit-learn=0.22.1`, **`numpy<1.20`** | 1.5 GB compressed from `osf.io/v46sc/download`, 9.8 GB extracted | Three defects before it runs: it drives snakemake with `--use-conda` and needs `--use-conda-off` here; its pinned sklearn needs python 3.8; and that sklearn imports `np.float`, removed in numpy 1.20, which kills every classify step *after* eight minutes of real work. Its default `--include-groups` is `dsDNAphage,ssDNA` — on wastewater the RNA viruses are the point, so the headline run passes all five. |
| Jaeger's score thresholds | 1.26.5 | none | `--rc` (reliability, default 0.1) and `--pc` (phage probability, default 0.5) are its decision thresholds, and **moving them to 0 and 0.01 changes nothing**: `results/dna_arm/` reads byte-identical panel calls at the relaxed window and at the relaxed thresholds. Its prediction is an argmax over its classes and `--pc` only gates a call that has already won, so lowering it cannot add a call another class won. Its RNA retention is 0.0% at r20 at every setting and 15% at r00, so **its RNA column is scope, not configuration**, and its RNA rungs below r00 are not readable. |
| Jaeger | 1.26.5, `pip install 'jaeger-bio[cpu]'` | none — weights bundled | **`--min-len` below `--fsize` (default 2,000) is silently overridden** and the run proceeds, so a caller who lowers only `--min-len` gets a table covering 1.5% of this assembly that looks complete; the two runs' tables were byte-identical, which is how it was caught. Lower the window too: `--fsize 500 --stride 400 --min-len 500`. **The window is also the whole difference between two published ladders:** at defaults Jaeger retains 36.7% of the r05 rung, at the relaxed window 21.7%. Relaxing it costs sensitivity on long clean genomes and is the only thing that lets it see short real contigs, so a run must use ONE setting across both its ladder and its background arms — `results/opensource_bench/` used defaults for one and the relaxed window for the other, and `results/bench_matched/` reports both settings on all arms. |
| DIAMOND | as pinned above | `viral.1.protein.faa.gz`, 722,823 proteins | The cascade's own protein tier re-run as a benchmark column. The other three parts of that RefSeq release path do not exist and answer with an HTML 404 that `gzip` rejects, so a loop fetching four parts would have built a different index and said nothing. |
| geNomad's six-module path | as pinned above | as pinned above | `--cleanup` exists on `annotate` and `find-proviruses` and **not** on `marker-classification`, `nn-classification`, `aggregated-classification` or `summary`: geNomad answers `No such option` and exits, which under `&&` chaining leaves a directory holding two of six modules' outputs and no aggregated table. `results/bench_matched/` caught it because the shared parser raises rather than returning an empty frame. |
| VirSorter2's group list, in bash | as pinned above | as pinned above | **`GROUPS` is a readonly special array in bash.** `GROUPS=dsDNAphage,...` fails silently and `$GROUPS` expands to `0`, so VirSorter2 is handed `--include-groups 0`, refuses it with one CRITICAL line, and then **runs anyway** to a snakemake `MissingInputException` four frames down a per-group log. Name the variable anything else; `experiments/viral_calls_run.sh` uses `VSGROUPS`. |
| UniProt Swiss-Prot | release of 2026-12-04, 576,073 sequences | `uniprot_sprot.fasta.gz`, 94 MB | The cellular side of `results/viral_calls/`'s share field, and the second index of the run whose config declared two and whose stage searched one (`results/redefine_pile/`). Declared `cellular` in `experiments/reference_classes.json`, so a hit against it is background removal and never a viral call. **But 18,111 of the 576,073 entries, 3.14%, name a virus, phage, viridae or viroid**, and on twelve known viral genomes 5,982 of 5,982 significant rows hit one of them — so used as the cellular side of a ratio it answers with its own viral entries and the ratio reads ~0.5 on a genuine virus by construction. The class declares how a hit is READ, not what the index contains. Control: `sprot_nonviral`, the same file with those entries dropped, 557,962 kept, built by `experiments/viral_calls_run.sh`. |
| NCBI taxonomy | `taxdump.tar.gz`, `nodes.dmp` only, 3,047,384 nodes | 293,438 taxids under Viruses (10239) | Splits the Kraken2 background arm into two instruments agreeing and a false-call rate. Without it that arm is an upper bound and `viral_call_arms.py` says so by name rather than reporting it as a rate. |
## What the install needs besides these

A **C toolchain**, measured on 2026-12-03 while building the container image. `mappy==2.31`
publishes no wheel for CPython 3.13, so pip compiles minimap2's sources for it and the
compile needs `gcc`. The GitHub runner has one already, which is why neither CI job ever
showed this; a fresh container does not, and the environment solve fails on the pinned
version of the library the whole nucleotide cascade runs through. `Dockerfile` installs
`build-essential` before the solve for that reason. Moving the pin to a version with a
wheel would be the other fix and is not available: fifteen committed manifests record
mappy 2.31, so moving it is a provenance change and forces a re-run of what it describes.

So PLAN.md 4's "`conda env create -f environment.yml && pip install .` is the whole
install" holds on a machine with a compiler, and the image is where that stops being a
condition on the reader's machine.

## Recorded, not pinned

Versions the committed manifests record but no code enforces. A run with another version
writes that version into its own manifest; whether it changes a number is unmeasured.

| Tool | Recorded | Used by |
|---|---|---|
| minimap2 | 2.31-r1302 (3 manifests), 2.28-r1209 (1) | `pair_ladder.py`, `path_settings_absorption.py`. The cascade uses `mappy` 2.31 instead, the same release. Pinned above since `ec2_prod.py` stages it. |
| MEGAHIT | v1.2.9 | `residue_assembly.py`, `pair_ladder.py`. Pinned above since `ec2_prod.py` stages it. |
| SPAdes / metaSPAdes | v4.3.0 | `pair_ladder.py` |
| PenguiN | 5.cf8933-MPI | `pair_ladder.py` |
| Haploflow | not recorded | `pair_ladder.py` |
| Infernal (`cmscan`) | not recorded | `residue_report.py`'s `rfam` field, and nothing else. **It is in neither `environment.yml` nor any staging script, so the documented install cannot run that field** — found when a production run's first seed finished with `--report-without rfam` and a tripwire asked why nothing passed `--cmscan-bin`. The field is therefore reported as not searched by name rather than as a zero, and `hapax run` resolves the binary only when the field is requested, so asking for it on a machine without Infernal is a refusal before the run starts instead of a container path that exists on one machine. Adding it to the install means pinning a version and re-running what the `rfam` field appears in. |

`experiments/codon_assembler/` is the archived first direction and keeps its own
dependencies (it also drives `seqkit`, `samtools` and `genomad`). Its Rust crate builds
with `cargo test --release` from that directory and its Python tests run with
`python3 -m pytest python/tests` from there; neither is part of the root suite.

### The pin is not the build behind every committed structural result

`results/structure_sort/` was produced by foldseek **9-427df8a**, which reads ProstT5 as
`model.safetensors`, and its own run manifest records that; this table pins
**10-941cd33**, which reads `prostt5-f16.gguf`. The two translators are not
interchangeable: on the 322 genes of that stage they disagree on **2.17% of 105,211
residues**, on 202 of the 322 proteins, and on up to **27.8% of one protein's**. Scoring
the same genes under the current pin reproduces the stage's count (65) but 255 bit scores
and 85 best-superfamily calls differ; replaying release 9 reproduces it exactly, gene for
gene. Measured in `results/structure_range/`.

**The token cache is keyed by each sequence's own hash and not by the translator**, so a
cache shared between two foldseek releases silently blends them inside one result. Keep
one cache per translator build, and record which build a cache was filled by.
