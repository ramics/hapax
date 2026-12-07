#!/usr/bin/env bash
# Every invocation behind results/rna_all/, in order. Read experiments/rna_all.json first.
#
# STAGING, 2026-12-07, one 4-vCPU 15 GB container, $0. The arms reuse
# experiments/rna_only_scope_run.sh's staging unchanged and add three things: the
# production library's own 45,180 committed contigs re-searched so a looser point can be
# priced on them, their dinucleotide-shuffled twin, and a 500 nt RNA band.
#
# FOUR TRAPS, three of which cost a re-run:
#   1. THE DECLARED AXIS WAS THE WRONG ONE. region_contest.read_hsps drops every HSP above
#      E = 1e-5 BEFORE any bitscore floor, so sweeping the operating bitscore does nothing
#      below about 40 bits: the protein tier reads 5,442 at 50 and 5,758 at 40/35/30/25
#      alike, and the shuffled arm stays at exactly 0 although its table holds 1.48 MB of
#      rows. The E-value is the binding floor on this library and it is an operating point
#      no number in this repo carries. Amendment 2; read_hsps now takes it as a keyword.
#   2. THE LABEL TABLE MUST COME FROM EVERY SUBJECT IN EVERY HIT FILE AT ANY E-VALUE. Built
#      from the tables read at 1e-5, a subject reachable only at a looser E-value is absent,
#      and an absent subject reads as not-RNA - so the looser points refuse exactly the
#      calls they exist to admit, by an amount that depends on which other arms share the
#      invocation. Measured: 343 in scope at E=1e-3 with four arms, 351 with eight, from
#      identical tables. grid_point now RAISES on a subject missing from the table.
#   3. THE WITNESS TABLE IS PER ARM GROUP. The production arms, the benchmark arms and the
#      panel arms were searched against different indexes and implicate different subjects.
#      Passing one group's blastp for another applies the witness to a subject set it does
#      not cover, and a witness that keeps a call it never saw is indistinguishable from a
#      witness that was never applied.
#   4. THE BAND IS CUT BY THIS SCRIPT, NOT BY public_bench_sets.py, whose --bands consumes
#      that script's shared RNG and gives 997 plasmid fragments where the published number
#      is 995.
set -euxo pipefail
S=${STAGE:-/home/user/stage}
O=$S/rna_all
W=$S/wk_rna
HAPAX=${HAPAX:-/home/user/hapax}
cd "$HAPAX"
RESULTS=${RESULTS:-$HAPAX/results/rna_all}
D=$S/mamba/envs/hapaxtools/bin/diamond
FMT=$(python3 -I -c "import sys;sys.path.insert(0,'experiments');import search_hits;
print(' '.join(search_hits.outfmt_args(diamond=True)))")

# ---- 0. everything results/rna_only_scope/ staged, unchanged ---------------------------
bash experiments/rna_only_scope_run.sh

# ---- 1. the production library's contigs, their null, and the searches -----------------
mkdir -p "$O"
if [ ! -s "$O/contigs.fna" ]; then
  zcat results/prod_SRR34217566/sample_contigs.fa.gz > "$O/contigs.fna"
fi
if [ ! -s "$O/shuffled.fna" ]; then
  # The shared dinucleotide shuffle through distant_range.write_null_arm, imported, never
  # a local copy: two scripts each carried their own and both returned the input unchanged
  # on a dead-ended walk, which supplied 304 of 304 of a null's significant hits.
  python3 -I -c "
import sys, json; sys.path.insert(0,'experiments')
from pathlib import Path
import distant_range
print(json.dumps(distant_range.write_null_arm(Path('$O/contigs.fna'), Path('$O/shuffled.fna'), 1)))
" > "$O/shuffle_census.json"
fi

for arm in contigs shuffled; do
  if [ ! -s "$O/viral_$arm.tsv" ]; then
    echo "=== $(date -Is) blastx $arm vs viral r222"
    "$D" blastx --db "$S/work_protein/idx_r222" --query "$O/$arm.fna" \
      --out "$O/viral_$arm.tsv" $FMT --evalue 10 --sensitive --quiet --threads 4
  fi
done
for arm in contigs shuffled; do
  if [ ! -s "$O/cell_$arm.tsv" ]; then
    echo "=== $(date -Is) blastx $arm vs sprot_name"
    "$D" blastx --db "$S/cmp/sprot_name" --query "$O/$arm.fna" \
      --out "$O/cell_$arm.tsv" $FMT --evalue 10 --sensitive --quiet --threads 4
  fi
done
echo STAGE_RNA_ALL_DONE

# ---- 2. the 500 nt RNA band, cut once with a declared seed, then searched --------------
python3 -I experiments/rna_all.py band --fasta "$S/sets/arms/nonrefseq_RNA.fna" \
  --width 500 --out "$O/nonrefseq_RNA_b500.fna" --census "$O/band_census.json" --seed 1
mkdir -p "$O"

if [ ! -s "$O/nonrefseq_RNA_b500_shuffled.fna" ]; then
  python3 -I -c "
import sys, json; sys.path.insert(0,'experiments')
from pathlib import Path
import distant_range
print(json.dumps(distant_range.write_null_arm(
    Path('$O/nonrefseq_RNA_b500.fna'), Path('$O/nonrefseq_RNA_b500_shuffled.fna'), 1)))
" > "$O/band_shuffle_census.json"
fi

for arm in nonrefseq_RNA_b500 nonrefseq_RNA_b500_shuffled; do
  if [ ! -s "$O/viral_$arm.tsv" ]; then
    echo "=== $(date -Is) blastx $arm vs viral r222"
    "$D" blastx --db "$S/work_protein/idx_r222" --query "$O/$arm.fna" \
      --out "$O/viral_$arm.tsv" $FMT --evalue 10 --sensitive --quiet --threads 4
  fi
  if [ ! -s "$O/cell_$arm.tsv" ]; then
    echo "=== $(date -Is) blastx $arm vs sprot_name"
    "$D" blastx --db "$S/cmp/sprot_name" --query "$O/$arm.fna" \
      --out "$O/cell_$arm.tsv" $FMT --evalue 10 --sensitive --quiet --threads 4
  fi
done

if [ ! -s "$O/witness_vs_sprot.tsv" ]; then
  echo "=== $(date -Is) witness subjects over the deeper arms"
  H=""
  for f in "$O"/viral_*.tsv; do H="$H --hits $f"; done
  python3 -I experiments/witness_subjects.py \
    --viral-faa "$S/refseq/viral.1.protein.faa.gz" $H \
    --out "$O/witness_subjects.faa" --census "$O/witness_census.json"
  "$D" blastp --db "$S/cmp/sprot_name" --query "$O/witness_subjects.faa" \
    --out "$O/witness_vs_sprot.tsv" $FMT --evalue 10 --sensitive --quiet --threads 4
fi
echo STAGE_RNA_ALL2_DONE

# ---- 3. the grid ----------------------------------------------------------------------
mkdir -p "$RESULTS"
python3 -I experiments/rna_all.py \
  --arm prod_contigs="$O/viral_contigs.tsv,$O/cell_contigs.tsv" \
  --arm prod_shuffled="$O/viral_shuffled.tsv,$O/cell_shuffled.tsv" \
  --arm nonrefseq_RNA_b500="$O/viral_nonrefseq_RNA_b500.tsv,$O/cell_nonrefseq_RNA_b500.tsv" \
  --arm nonrefseq_RNA_b500_shuffled="$O/viral_nonrefseq_RNA_b500_shuffled.tsv,$O/cell_nonrefseq_RNA_b500_shuffled.tsv" \
  --arm neg_plasmid_b1500="$S/out_r222/calls_protein_tier_r222_neg_plasmid_b1500.tsv,$S/out_plasmid/rivals_cellular_name_neg_plasmid_b1500.tsv" \
  --arm nonrefseq_dsDNAphage_b1500="$S/out_r222/calls_protein_tier_r222_nonrefseq_dsDNAphage_b1500.tsv,$S/out_plasmid/rivals_cellular_name_nonrefseq_dsDNAphage_b1500.tsv" \
  --arm panel_genomes="$W/hits/viral_panel_genomes.tsv,$W/hits/cell_panel_genomes.tsv" \
  --arm panel_fragments="$W/hits/viral_panel_fragments.tsv,$W/hits/cell_panel_fragments.tsv" \
  --tier-of panel_genomes=id35 --tier-of panel_genomes=id25 \
  --tier-of panel_fragments=id35 --tier-of panel_fragments=id25 \
  --panel-cds-hits "$W/hits/panel_cds_blastp.tsv" \
  --arm-names prod_contigs="$O/contigs.fna" --arm-names prod_shuffled="$O/shuffled.fna" \
  --arm-names nonrefseq_RNA_b500="$O/nonrefseq_RNA_b500.fna" \
  --arm-names nonrefseq_RNA_b500_shuffled="$O/nonrefseq_RNA_b500_shuffled.fna" \
  --arm-names neg_plasmid_b1500="$S/sets" \
  --arm-names nonrefseq_dsDNAphage_b1500="$S/sets" \
  --subject-cellular default="$O/witness_vs_sprot.tsv" \
  --subject-cellular neg_plasmid_b1500="$S/work_protein/witness_vs_sprot.tsv" \
  --subject-cellular nonrefseq_dsDNAphage_b1500="$S/work_protein/witness_vs_sprot.tsv" \
  --subject-cellular panel_genomes="$W/witness_vs_sprot.tsv" \
  --subject-cellular panel_fragments="$W/witness_vs_sprot.tsv" \
  --viral-faa "$S/refseq/viral.1.protein.faa.gz" \
  --catalog "$S/work/viral_r222.tsv" --catalog "$S/work/viral_r238.tsv" \
  --nodes-dmp "$S/db/nodes.dmp" --fates results/contig_fates/contig_fates_s1.tsv \
  --expect neg_plasmid_b1500:377/188/137/0 \
  --out "$RESULTS" --seed 1

python3 -I experiments/rna_all_tables.py --manifest "$RESULTS/rna_all_s1.json" \
  --out "$RESULTS/TABLES.md"
