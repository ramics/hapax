#!/usr/bin/env bash
# Every invocation behind results/public_bench/, in order.
#
# WHY THIS FILE EXISTS. The same reason `experiments/viral_calls_run.sh` exists: which
# output directory holds which arm is the only thing standing between a run and a census
# of the wrong population, and this run has 54 arms over three index dates. It is also
# where the staging facts live, because four tools and five external downloads is more
# than a README paragraph can carry.
#
# WHAT IT NEEDS STAGED, with what was measured while staging it on 2026-12-04:
#   * micromamba, one environment per tool. conda.anaconda.org, pypi, zenodo, osf.io,
#     ftp.ncbi.nlm.nih.gov, ictv.global and portal.nersc.gov all answer this container.
#   * DIAMOND 2.1.10 (TOOLS.md's pin), in its own env with BLAST+ and seqkit.
#   * RefSeq viral `viral.1.protein.faa.gz` (722,823 proteins) and `viral.1.1.genomic.fna.gz`.
#     The protein count is EXACTLY the number of YP_/NP_/AP_ accessions in release 238's
#     catalogue, which is a check on the whole time-split construction and not a
#     coincidence: the catalogue and the release are the same release.
#   * Three filtered release catalogues. The full catalogues are 1.1-3.4 GB gzipped, so
#     they are streamed and filtered to the viral directory rather than stored:
#       curl -sS <url> | zcat | awk -F'\t' '$4 ~ /viral/ {print $3"\t"$1"\t"$2"\t"$6}'
#     Release 97 = 2020-01-09, release 222 = 2024-03-09, release 238 = current. Why those
#     three is declared in `experiments/public_benchmarks.json`, not here.
#   * ICTV VMR `VMR_MSL41.v1.20260729.xlsx` (CC BY 4.0) and NCBI `taxdump.tar.gz`.
#   * Zenodo 4297575 (CC BY 4.0): `non-refseq-genomes.tgz` (509 MB),
#     `genomes-plasmid.fna.gz` (263 MB), and both published benchmark tables.
#   * geNomad 1.9.0 with database 1.7. Its `genomad_db.index` hashes to
#     0a34d3ecfe1ee8eccd28b42aad8da18166ef8690a990ae584af777ae840d936a, the SAME hash
#     `results/opensource_bench/` recorded on two other machines, so this is that database
#     build and not another.
#   * VirSorter2 2.2.2 with its 9.8 GB database, Jaeger 1.26.5.
#
# FOUR INSTALL TRAPS NEW TO THIS RUN, none of them in TOOLS.md before it:
#   1. geNomad's bioconda package does NOT pull `mmseqs` or `aragorn`. `genomad annotate`
#      gets as far as printing its output plan and then exits 1 with "These dependencies
#      are missing", so the failure looks like a configuration problem in the run rather
#      than a missing package.
#   2. `-t` is valid on geNomad's four searching/scoring modules and NOT on
#      `aggregated-classification` or `summary`, which answer "No such option '-t'" and
#      exit 2. Same family as the `--cleanup` trap: under chaining it leaves four of six
#      modules' outputs and no aggregated table.
#   3. VirSorter2's bioconda package does not pull `snakemake`, and `virsorter run` shells
#      out to the bare name, so it dies with `/bin/sh: 1: snakemake: not found` AFTER
#      writing its config - which reads as a config error. Its env's bin must also be on
#      PATH, because that shell-out does not use the interpreter's own directory.
#   4. Jaeger's subcommand is `predict`, not `run`, and it exits **1** when every record in
#      an arm is below its window. That is a refusal of the whole arm, not a crash, and it
#      has to be told apart from a crash by the message - which is what
#      `public_bench_tools.py`'s JAEGER_DECLINED_ALL does. Reporting it as a failure hides
#      the largest term in this comparison; reporting it as "0 calls" says the tool looked.
set -euo pipefail
S=${STAGE:-/home/user/stage}
HAPAX=${HAPAX:-/home/user/hapax}
OUT=${OUT:-$S/pb}
cd "$HAPAX"
DIAMOND=$S/mamba/envs/hapaxtools/bin/diamond
GENOMAD=$S/mamba/envs/genomad/bin/genomad
VIRSORTER=$S/mamba/envs/vs2/bin/virsorter
JAEGER=$S/jaegervenv/bin/jaeger
VSGROUPS=dsDNAphage,ssDNA,RNA,NCLDV,lavidaviridae   # never `GROUPS`: readonly in bash

# ---- 1. the arms, and the three indexes that differ only in their date ---------------
python3 -I experiments/public_bench_sets.py \
  --work "$S/work" --out "$S/sets" --seed 1 \
  --index-fasta "$S/refseq/viral.1.protein.faa.gz" \
  --genomic-fasta "$S/refseq/viral.1.1.genomic.fna.gz" \
  --catalog 97="$S/work/viral_r97.tsv" \
  --catalog 222="$S/work/viral_r222.tsv" \
  --catalog 238="$S/work/viral_r238.tsv" \
  --nonrefseq-tgz "$S/work/non-refseq-genomes.tgz" \
  --plasmid-fna "$S/work/genomes-plasmid.fna.gz"

# ---- 2. per-query labels from two external sources, neither of them this repo --------
python3 -I experiments/public_bench_labels.py \
  --sets "$S/sets" --out "$OUT" --seed 1 \
  --nodes-dmp "$S/db/nodes.dmp" --names-dmp "$S/db/names.dmp" \
  --vmr-xlsx "$S/work/VMR_MSL41.xlsx"

# ---- 3. the protein tier, one invocation per index date, over the arms that date can
#         actually answer for. Three dates over 22 arms is 66 DIAMOND searches and most of
#         them answer no question: the comparison runs at r222, the handicap and the 2020
#         deposit's clean date run at r97, and r238 is the leaky control that has only to
#         read near 100%. A completed hits table is reused, so a stage can be re-entered.
mk(){ local out=""; for a in "$@"; do out="$out --protein-only-arm $a --protein-only-arm ${a}_shuffled"; done; echo "$out"; }
mkarm(){ local out=""; for a in "$@"; do out="$out --arm $a --arm ${a}_shuffled"; done; echo "$out"; }
CORE="timesplit_whole timesplit_b1500 timesplit_b3000 nonrefseq_RNA neg_plasmid_b1500"
REST="timesplit_b500 timesplit_b5000 nonrefseq_RNA_b1500 nonrefseq_RNA_b3000 neg_plasmid_b500 neg_plasmid_b5000"

python3 -I experiments/public_bench_tools.py --sets "$S/sets" --out "$S/out_r222" \
  --work "$S/work_protein" --seed 1 --threads 4 --diamond "$DIAMOND" \
  --index r222="$S/sets/index_r222.faa" $(mk $CORE) --skip-published-tools
python3 -I experiments/public_bench_tools.py --sets "$S/sets" --out "$S/out_r222b" \
  --work "$S/work_protein" --seed 1 --threads 4 --diamond "$DIAMOND" \
  --index r222="$S/sets/index_r222.faa" $(mk $REST) --skip-published-tools
python3 -I experiments/public_bench_tools.py --sets "$S/sets" --out "$S/out_r97" \
  --work "$S/work_protein" --seed 1 --threads 4 --diamond "$DIAMOND" \
  --index r97="$S/sets/index_r97.faa" \
  $(mk timesplit_whole timesplit_b1500 nonrefseq_RNA nonrefseq_RNA_b1500 \
       nonrefseq_RNA_b3000 neg_plasmid_b1500) --skip-published-tools
python3 -I experiments/public_bench_tools.py --sets "$S/sets" --out "$S/out_r238" \
  --work "$S/work_protein" --seed 1 --threads 4 --diamond "$DIAMOND" \
  --index r238="$S/refseq/viral.1.protein.faa.gz" \
  --protein-only-arm timesplit_whole --protein-only-arm timesplit_b1500 \
  --protein-only-arm nonrefseq_RNA_b1500 --protein-only-arm neg_plasmid_b1500 \
  --skip-published-tools

# ---- 4. the family-held-out index and its arm. A different question from the time
#         split: not "is the query in the database" but "is anything from its family".
#         The earlier held-out-index arm barely moved when 147 of 157 panel proteins were
#         dropped, which is what makes the family the interesting unit.
python3 -I experiments/public_bench_family.py \
  --sets "$S/sets" --labels "$OUT" --catalog "$S/work/viral_r222.tsv" \
  --index-fasta "$S/sets/index_r222.faa" --nodes-dmp "$S/db/nodes.dmp" \
  --names-dmp "$S/db/names.dmp" --out "$S/famidx" --seed 1
python3 -I experiments/public_bench_tools.py --sets "$S/sets" --out "$S/out_fam" \
  --work "$S/work_fam" --seed 1 --threads 4 --diamond "$DIAMOND" \
  --index rFAM="$S/famidx/index_family_heldout.faa" \
  $(mk timesplit_whole timesplit_b1500 neg_plasmid_b1500) \
  --protein-only-arm timesplit_b3000 --skip-published-tools

# ---- 5. geNomad and Jaeger over the comparison arms. geNomad is the reduced
#         42,098-marker set: the full 227,897-profile index does not allocate in 15 GB
#         (mmseqs does not split a profile target). That costs geNomad sensitivity and is
#         stated wherever its number appears.
#         ONE invocation over every arm, not a loop over two arm sets into one --out: the
#         manifest is per invocation, so the second pass replaced the first's results and
#         the report read 48 of 88 rows with the 40 missing ones being the headline arms.
#         `public_bench_tools.py` now refuses that write, and this is the shape that does
#         not provoke it. Resumability comes from the per-arm caches, not from splitting
#         the invocation.
PATH=$S/mamba/envs/genomad/bin:$PATH python3 -I experiments/public_bench_tools.py \
  --sets "$S/sets" --out "$S/out_cmp" --work "$S/work_cmp" --seed 1 --threads 4 \
  --diamond "$DIAMOND" --index r222="$S/sets/index_r222.faa" --index-for-others r222 \
  --genomad "$GENOMAD" --genomad-db "$S/db/genomad/genomad_db" --genomad-minimal \
  --jaeger "$JAEGER" $(mkarm $CORE $REST)

# ---- 6. the production rule's column. The protein tier is the route
#         results/bench_matched/ reports and so the only one a reader can line up against
#         it; results/region_contest/ then replaced the bare threshold with a rule that
#         cut the false-call rate 11x. Benchmarking only the pre-rule route would compare
#         hapax to three tools on a route hapax no longer ships.
python3 -I experiments/public_bench_contest.py --sets "$S/sets" --protein "$S/out_r222" \
  --out "$S/out_contest" --work "$S/work_contest" --sprot-gz "$S/uniprot_sprot.fasta.gz" \
  --diamond "$DIAMOND" --index r222 --threads 4 --seed 1 \
  --arm timesplit_whole --arm timesplit_b1500 --arm timesplit_b3000 \
  --arm nonrefseq_RNA --arm neg_plasmid_b1500

# ---- 7. VirSorter2, on a length regime it can afford. 8m45s per 500 contigs and it
#         scales with sequence, so the whole-genome arm (31.4 Mbp) would be about three
#         hours on 4 vCPUs and its shuffled twin another three. The omission is recorded
#         as a scheduling decision rather than a property of the tool - the same statement
#         results/opensource_bench/ had to make, kept explicit rather than inherited.
PATH=$S/mamba/envs/vs2/bin:$PATH python3 -I experiments/public_bench_tools.py \
  --sets "$S/sets" --out "$S/out_vs2" --work "$S/work_vs2" --seed 1 --threads 4 \
  --diamond "$DIAMOND" --index r222="$S/sets/index_r222.faa" --index-for-others r222 \
  --virsorter "$VIRSORTER" --virsorter-db "$S/db/vs2db" --virsorter-min-len 1500 \
  $(mkarm timesplit_b1500 timesplit_b3000 nonrefseq_RNA nonrefseq_RNA_b1500 \
          nonrefseq_RNA_b3000 neg_plasmid_b1500)
#         The two fragmented nonrefseq bands are here for ONE reason: they are the bands
#         VirSorter2's own deposited recall is usable at, so they are the only place this
#         harness can be checked against its authors' number for the same tool on the same
#         sequences. Without them the anchor compares their 1.5 kb figure to our
#         unfragmented arm, which is not a disagreement, it is two different questions.

# ---- 8. the report, which refuses an arm whose declared leak is not its measured one.
#         --record-measured-leak is passed because one arm's declaration IS wrong and the
#         correction is on the record in experiments/public_benchmarks.json; without the
#         flag the report stops, which is the behaviour the flag exists to make visible.
#         The report writes INTO the repository, because `results/public_bench/TABLES.md`
#         is what REPORT.md quotes and a table living only in a staging directory is a
#         number without provenance the moment the container is reclaimed.
RESULTS=${RESULTS:-$HAPAX/results/public_bench}
mkdir -p "$RESULTS"
python3 -I experiments/public_bench_report.py \
  --sets "$S/sets" --labels "$OUT" --out "$RESULTS" --seed 1 \
  --protein "$S/out_r222" --protein "$S/out_r222b" --protein "$S/out_r97" \
  --protein "$S/out_r238" --protein "$S/out_fam" \
  --tools "$S/out_cmp" --tools "$S/out_vs2" \
  --contest "$S/out_contest" \
  --published-table "$S/work/vs2_non-dsDNAphage-benchmark.tsv" \
  --record-measured-leak
cp "$S/out_contest/contest_s1.json" "$S/famidx/family_heldout_s1.json" \
   "$S/pb/labels_s1.json" "$RESULTS/"
for d in out_r222 out_r222b out_r97 out_r238 out_fam out_cmp out_vs2; do
  cp "$S/$d/tools_s1.json" "$RESULTS/tools_${d#out_}_s1.json"
done
