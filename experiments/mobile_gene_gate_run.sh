#!/usr/bin/env bash
# Every invocation behind results/mobile_gene_gate/, in order.
#
# WHY THIS FILE EXISTS. Same reason as experiments/plasmid_ambiguity_run.sh: which output
# directory holds which arm is the only thing between a run and a census of the wrong
# population, and this run has nine query arms over three index dates, two profile
# libraries and a plasmid arm built twice from two different sources.
#
# WHAT IT NEEDS STAGED, with what was measured while staging it on 2026-12-06:
#   * micromamba, one environment: DIAMOND 2.1.10 (TOOLS.md's pin) + BLAST+ + seqkit.
#   * pyhmmer and pyrodigal-gv from pypi, at requirements.txt's pins.
#   * RefSeq viral release 238 (`viral.1.protein.faa.gz`, `viral.1.1.genomic.fna.gz`) and
#     THREE filtered release catalogues - 97, 222 and 238. 97 is the extra one and is what
#     makes the second, more distant index date possible; it is already a declared release
#     in experiments/public_benchmarks.json.
#   * Swiss-Prot `uniprot_sprot.fasta.gz`, NCBI `taxdump.tar.gz`, the ICTV VMR xlsx.
#   * Zenodo 4297575 (CC BY 4.0): `genomes-plasmid.fna.gz`, `non-refseq-genomes.tgz`.
#   * Pfam-A.hmm.gz, sha256 277356d1ceeba7ed3fc554bfe0ad58fdd87e52c26c1cf490cc90610dbc098f0e
#     - the same release results/plasmid_ambiguity/ hashed.
#   * No geNomad, no VirSorter2, no Jaeger: this experiment compares the cascade against
#     itself and reads results/plasmid_ambiguity/tiers.tsv for the tiering, which is
#     committed.
#
# FOUR TRAPS, two inherited and two new:
#   1. `public_bench_sets.py --bands ...` does not reproduce the published arms; the bands
#      list is consumed by the shared RNG. Pass no --bands. (Inherited.)
#   2. A sets run started before a release catalogue finished streaming reads a truncated
#      catalogue and writes a complete-looking manifest. (Inherited.)
#   3. NEW: omitting --nonrefseq-tgz and --plasmid-fna leaves the TIME-SPLIT arms
#      byte-identical, because they are drawn before those two blocks touch the shared RNG.
#      That is asserted below with `cmp`, not assumed - it is what makes the release-97
#      rung comparable to the release-222 one.
#   4. NEW: scan ONE profile library per class, not one per declared breadth. The breadths
#      are nested and are filters on the family names in sets.json; an earlier version
#      searched a library per breadth, read them by file name, and silently picked up a
#      stale pre-audit library left in the stage directory.
set -euo pipefail
S=${STAGE:-/home/user/stage}
HAPAX=${HAPAX:-/home/user/hapax}
cd "$HAPAX"
D=$S/mamba/envs/hapaxtools/bin/diamond
FMT=$(python3 -I -c "import sys;sys.path.insert(0,'experiments');import search_hits;
print(' '.join(search_hits.outfmt_args(diamond=True)))")

# ---- 1. the instrument. Two profile libraries and the nested set memberships ----------
python3 -I experiments/mobile_gene_gate.py --stage select \
  --pfam-hmm-gz "$S/pfam/Pfam-A.hmm.gz" --hmm-dir "$S/hmm" --out "$S/mgg"

# ---- 2. the published arms, exactly as results/plasmid_calls/ draws them --------------
python3 -I experiments/public_bench_sets.py --work "$S/work" --out "$S/sets" --seed 1 \
  --index-fasta "$S/refseq/viral.1.protein.faa.gz" \
  --genomic-fasta "$S/refseq/viral.1.1.genomic.fna.gz" \
  --catalog 222="$S/work/viral_r222.tsv" --catalog 238="$S/work/viral_r238.tsv" \
  --nonrefseq-tgz "$S/work/non-refseq-genomes.tgz" \
  --plasmid-fna "$S/work/genomes-plasmid.fna.gz"
python3 -I experiments/comparators.py --sprot-gz "$S/uniprot_sprot.fasta.gz" \
  --out "$S/cmp/sprot_name.fasta" --how name --census "$S/cmp/census_name.json"
"$D" makedb --in "$S/cmp/sprot_name.fasta" -d "$S/cmp/sprot_name" --quiet --threads 4

# ---- 3. the plasmid arm, rebuilt from NCBI as well. Not redundant: it is a second,
#         independent draw of the same 995 fragments, and the two are compared fragment by
#         fragment in the result. It is also what the run used while zenodo was down.
python3 -I experiments/mobile_gene_gate_plasmid_arm.py \
  --tiers results/plasmid_ambiguity/tiers.tsv --out "$S/sets_pl" --seed 1

# ---- 4. the protein tier, the comparator and the witness subjects, per index date -----
run_arms () {  # run_arms <setsdir> <outdir> <workdir> <index-label> <index-fasta> arms...
  local SETS=$1 OUT=$2 WK=$3 IDX=$4 FA=$5; shift 5
  local A=""; for a in "$@"; do A="$A --protein-only-arm $a"; done
  python3 -I experiments/public_bench_tools.py --sets "$SETS" --out "$OUT" --work "$WK" \
    --seed 1 --threads 4 --diamond "$D" --index "$IDX=$FA" $A --skip-published-tools
  mkdir -p "$S/riv"
  for a in "$@"; do
    [ -s "$S/riv/rivals_cellular_name_$a.tsv" ] && continue
    "$D" blastx --db "$S/cmp/sprot_name" --query "$SETS/arms/$a.fna" \
      --out "$S/riv/rivals_cellular_name_$a.tsv" $FMT --evalue 10 --sensitive --quiet \
      --threads 4
  done
  local H=""; for f in "$OUT"/calls_protein_tier_"$IDX"_*.tsv; do H="$H --hits $f"; done
  python3 -I experiments/witness_subjects.py \
    --viral-faa "$S/refseq/viral.1.protein.faa.gz" $H \
    --out "$WK/witness_subjects.faa" --census "$WK/witness_census.json"
  "$D" blastp --db "$S/cmp/sprot_name" --query "$WK/witness_subjects.faa" \
    --out "$WK/witness_vs_sprot.tsv" $FMT --evalue 10 --sensitive --quiet --threads 4
}
run_arms "$S/sets" "$S/out_full" "$S/work_full" r222 "$S/sets/index_r222.faa" \
  neg_plasmid_b1500 nonrefseq_dsDNAphage_b1500 nonrefseq_dsDNAphage_b1500_shuffled \
  nonrefseq_RNA nonrefseq_RNA_shuffled

# the time-split arms at r222, and the SAME arms at r97: trap 3's assertion is the cmp.
python3 -I experiments/public_bench_sets.py --work "$S/work" --out "$S/sets_ts" --seed 1 \
  --index-fasta "$S/refseq/viral.1.protein.faa.gz" \
  --genomic-fasta "$S/refseq/viral.1.1.genomic.fna.gz" \
  --catalog 222="$S/work/viral_r222.tsv" --catalog 238="$S/work/viral_r238.tsv"
python3 -I experiments/public_bench_sets.py --work "$S/work" --out "$S/sets_r97" --seed 1 \
  --index-fasta "$S/refseq/viral.1.protein.faa.gz" \
  --genomic-fasta "$S/refseq/viral.1.1.genomic.fna.gz" \
  --catalog 97="$S/work/viral_r97.tsv" --catalog 222="$S/work/viral_r222.tsv" \
  --catalog 238="$S/work/viral_r238.tsv"
cmp "$S/sets_r97/arms/timesplit_whole.fna" "$S/sets_ts/arms/timesplit_whole.fna"
cmp "$S/sets/arms/timesplit_whole.fna" "$S/sets_ts/arms/timesplit_whole.fna"
run_arms "$S/sets_ts" "$S/out_ts" "$S/work_ts" r222 "$S/sets_ts/index_r222.faa" \
  timesplit_whole timesplit_whole_shuffled timesplit_b1500 timesplit_b1500_shuffled
run_arms "$S/sets_r97" "$S/out_r97" "$S/work_r97" r97 "$S/sets_r97/index_r97.faa" \
  timesplit_whole timesplit_b1500 timesplit_b1500_shuffled

# the real assembly, from the contigs this repo commits, at the current release
mkdir -p "$S/sets2/arms"
zcat results/prod_SRR34217566/sample_contigs.fa.gz > "$S/sets2/arms/library_contigs.fna"
"$D" makedb --in "$S/refseq/viral.1.protein.faa.gz" -d "$S/refseq/viral_r238" \
  --quiet --threads 4
run_arms "$S/sets2" "$S/out_prod" "$S/work_prod" r238 "$S/refseq/viral.1.protein.faa.gz" \
  library_contigs

# ---- 5. the scans. One library per class over the implicated subjects and, where the
#         query side is measured, over the contigs' own predicted proteins.
scan () {  # scan <label> <subjects.faa> <contigs.fna...> -> $S/mgg_<label>
  local L=$1 FAA=$2; shift 2
  local ARGS=""
  for a in "$@"; do
    ARGS="$ARGS --faa subjects:$(basename "$a" .fna)=$FAA --contigs $(basename "$a" .fna)=$a"
  done
  python3 -I experiments/mobile_gene_gate.py --stage scan --hmm-dir "$S/hmm" \
    --out "$S/mgg_$L" $ARGS --threads 4
}
scan full "$S/work_full/witness_subjects.faa" \
  "$S"/sets/arms/{neg_plasmid_b1500,neg_plasmid_b1500_shuffled}.fna \
  "$S"/sets/arms/{nonrefseq_dsDNAphage_b1500,nonrefseq_dsDNAphage_b1500_shuffled}.fna \
  "$S"/sets/arms/{nonrefseq_RNA,nonrefseq_RNA_shuffled}.fna
scan ts "$S/work_ts/witness_subjects.faa" \
  "$S"/sets_ts/arms/{timesplit_whole,timesplit_b1500,timesplit_b1500_shuffled}.fna
scan r97 "$S/work_r97/witness_subjects.faa" \
  "$S"/sets_r97/arms/{timesplit_whole,timesplit_b1500}.fna
scan lib "$S/work_prod/witness_subjects.faa" "$S/sets2/arms/library_contigs.fna"

# ---- 6. the gate. --expect turns the published columns into preconditions. ------------
RESULTS=${RESULTS:-$HAPAX/results/mobile_gene_gate}
mkdir -p "$RESULTS"
python3 -I experiments/mobile_gene_gate.py --stage gate --hmm-dir "$S/hmm" \
  --out "$S/gate_full" --scans "$S/mgg_full/scans.json" --sets "$S/sets" \
  --protein "$S/out_full" --rivals "$S/riv" \
  --subject-cellular "$S/work_full/witness_vs_sprot.tsv" --index r222 \
  --gate-arm neg_plasmid_b1500 --gate-arm nonrefseq_dsDNAphage_b1500 \
  --gate-arm nonrefseq_dsDNAphage_b1500_shuffled --gate-arm nonrefseq_RNA \
  --gate-arm nonrefseq_RNA_shuffled --expect neg_plasmid_b1500:995/377/188/137 \
  --tiers results/plasmid_ambiguity/tiers.tsv \
  --viral-faa "$S/refseq/viral.1.protein.faa.gz" --negative-arm neg_plasmid_b1500 \
  --threads 4 --seed 1
python3 -I experiments/mobile_gene_gate.py --stage gate --hmm-dir "$S/hmm" \
  --out "$S/gate_ts" --scans "$S/mgg_ts/scans.json" --sets "$S/sets_ts" \
  --protein "$S/out_ts" --rivals "$S/riv" \
  --subject-cellular "$S/work_ts/witness_vs_sprot.tsv" --index r222 \
  --gate-arm timesplit_whole --gate-arm timesplit_b1500 \
  --viral-faa "$S/refseq/viral.1.protein.faa.gz" --threads 4 --seed 1
python3 -I experiments/mobile_gene_gate.py --stage gate --hmm-dir "$S/hmm" \
  --out "$S/gate_r97" --scans "$S/mgg_r97/scans.json" --sets "$S/sets_r97" \
  --protein "$S/out_r97" --rivals "$S/riv" \
  --subject-cellular "$S/work_r97/witness_vs_sprot.tsv" --index r97 \
  --gate-arm timesplit_whole --gate-arm timesplit_b1500 \
  --viral-faa "$S/refseq/viral.1.protein.faa.gz" --threads 4 --seed 1
python3 -I experiments/mobile_gene_gate.py --stage gate --hmm-dir "$S/hmm" \
  --out "$S/gate_lib" --scans "$S/mgg_lib/scans.json" --sets "$S/sets2" \
  --protein "$S/out_prod" --rivals "$S/riv" \
  --subject-cellular "$S/work_prod/witness_vs_sprot.tsv" --index r238 \
  --gate-arm library_contigs --expect library_contigs:45180/5795/1133/768 \
  --viral-faa "$S/refseq/viral.1.protein.faa.gz" --threads 4 --seed 1

# ---- 7. the outputs, and the tables generated from them ------------------------------
cp "$S/gate_full/mobile_gene_gate_s1.json" "$RESULTS/mobile_gene_gate_plasmid_s1.json"
cp "$S/gate_ts/mobile_gene_gate_s1.json" "$RESULTS/mobile_gene_gate_timesplit_s1.json"
cp "$S/gate_r97/mobile_gene_gate_s1.json" "$RESULTS/mobile_gene_gate_r97_s1.json"
cp "$S/gate_lib/mobile_gene_gate_s1.json" "$RESULTS/mobile_gene_gate_library_s1.json"
cp "$S/mgg/family_set.json" "$S/sets_pl/plasmid_arm_rebuild_s1.json" "$RESULTS/"
python3 -I experiments/mobile_gene_gate_tables.py \
  --result plasmid="$RESULTS/mobile_gene_gate_plasmid_s1.json" \
  --result timesplit="$RESULTS/mobile_gene_gate_timesplit_s1.json" \
  --result r97="$RESULTS/mobile_gene_gate_r97_s1.json" \
  --result library="$RESULTS/mobile_gene_gate_library_s1.json" \
  --family-set "$RESULTS/family_set.json" --out "$RESULTS/TABLES.md"
