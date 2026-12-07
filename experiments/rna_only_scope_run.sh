#!/usr/bin/env bash
# Every invocation behind results/rna_only_scope/, in order. Read
# experiments/rna_only_scope.json first; it is the pre-declaration.
#
# STAGING FACTS, 2026-12-07, one 4-vCPU 15 GB container, $0:
#   * The near arms reuse the staging of experiments/plasmid_below_one_run.sh stages 1-4
#     unchanged, plus ONE new arm pair: nonrefseq_RNA_b1500 and its shuffled twin. Those
#     fastas were already laid out by public_bench_sets.py and had never been searched -
#     the committed RNA numbers are all FULL LENGTH, which is why the matched-unit RNA
#     recall did not exist before this run.
#   * ftp.ncbi.nlm.nih.gov served viral.1.genomic.gbff.gz at sha256 c2a2f2cb..., BYTE-
#     IDENTICAL to the hash experiments/distant_panel.json declares, so the panel rebuilds
#     exactly and --expect-tier can assert the committed per-tier counts. It does: the
#     whole-genome arm reads 160/152/149/145/116, which is results/mobile_gate_distant/
#     gate.json's shipped_route column at every tier. That is a reproduction from clean.
#
# THREE TRAPS, each of which cost a re-run or would have:
#   1. public_bench_tools.py REFUSES to write a manifest that would drop arms it did not
#      measure this invocation. Adding one arm means passing EVERY arm, not just the new
#      one - the hit tables are cached on their output paths so the re-run is free, but the
#      first attempt wrote the tsv files and then refused the manifest, correctly.
#   2. The witness's blastp must be re-run after a new arm lands, because the new arm
#      implicates subjects the old table does not hold. A subject absent from that table
#      has no cellular rival and is never refused, so a stale witness table silently makes
#      the witness weaker on exactly the new arm. Note the direction: it would have
#      INFLATED the new arm's recall.
#   3. The distance arms are searched against r238 and the near arms against r222, so they
#      implicate different subjects and need their own witness table (--tier-subject-
#      cellular) and their own release catalogue (--catalog is repeatable). Passing one
#      arm's table for the other applies the witness to a subject set it does not cover,
#      and a witness that keeps a call it never saw is indistinguishable from a witness
#      that was never applied.
set -euxo pipefail
S=${STAGE:-/home/user/stage}
W=$S/wk_rna
HAPAX=${HAPAX:-/home/user/hapax}
cd "$HAPAX"
DIAMOND=$S/mamba/envs/hapaxtools/bin/diamond
RESULTS=${RESULTS:-$HAPAX/results/rna_only_scope}
FMT=$(python3 -I -c "import sys;sys.path.insert(0,'experiments');import search_hits;
print(' '.join(search_hits.outfmt_args(diamond=True)))")

# ---- 1. the new arm pair on the viral side, with EVERY arm passed (trap 1) -------------
A=""
for a in neg_plasmid_b1500 nonrefseq_dsDNAphage_b1500 nonrefseq_RNA \
         nonrefseq_RNA_b1500 timesplit_whole; do
  A="$A --protein-only-arm $a --protein-only-arm ${a}_shuffled"
done
python3 -I experiments/public_bench_tools.py --sets "$S/sets" --out "$S/out_r222" \
  --work "$S/work_protein" --seed 1 --threads 4 --diamond "$DIAMOND" \
  --index r222="$S/sets/index_r222.faa" $A --skip-published-tools

# ---- 2. the witness, re-run over every hit table including the new one (trap 2) --------
H=""; for f in "$S"/out_r222/calls_protein_tier_r222_*.tsv; do H="$H --hits $f"; done
python3 -I experiments/witness_subjects.py --viral-faa "$S/refseq/viral.1.protein.faa.gz" \
  $H --out "$S/work_protein/witness_subjects.faa" \
  --census "$S/work_protein/witness_census.json"
"$DIAMOND" blastp --db "$S/cmp/sprot_name" --query "$S/work_protein/witness_subjects.faa" \
  --out "$S/work_protein/witness_vs_sprot.tsv" $FMT --evalue 10 --sensitive --quiet \
  --threads 4

# ---- 3. the cascade over every arm, with the plasmid column asserted -------------------
python3 -I experiments/plasmid_calls.py --sets "$S/sets" --protein "$S/out_r222" \
  --out "$S/out_plasmid" --work "$S/work_plasmid" --diamond "$DIAMOND" \
  --comparator cellular_name="$S/cmp/sprot_name" \
  --subject-cellular "$S/work_protein/witness_vs_sprot.tsv" \
  --viral-faa "$S/refseq/viral.1.protein.faa.gz" --labels "$S/pb" \
  --arm neg_plasmid_b1500 --arm neg_plasmid_b1500_shuffled \
  --arm nonrefseq_dsDNAphage_b1500 --arm nonrefseq_dsDNAphage_b1500_shuffled \
  --arm nonrefseq_RNA --arm nonrefseq_RNA_shuffled \
  --arm nonrefseq_RNA_b1500 --arm nonrefseq_RNA_b1500_shuffled \
  --expect neg_plasmid_b1500:995/377/188 --threads 4 --seed 1

# ---- 4. the panel and the distance arms. Stages lifted from -------------------------
#         experiments/mobile_gate_distant_run.sh stages 1-4, flags included, which is what
#         makes --expect-tier's assertion mean anything. One shuffled seed here against
#         that run's five, declared: the question is whether the SCOPE rule charges
#         divergence, and the five-seed null is already a committed result.
step () { echo "=== $(date -Is) $*"; }
mkdir -p "$W/hits"
D=$DIAMOND
WK=$W

if [ ! -s "$WK/panel/members.json" ]; then
  step panel
  python3 -I experiments/mobile_gate_distant.py panel \
    --gbff "$S/refseq/viral.1.genomic.gbff.gz" --out "$WK/panel" --seed 1
fi
if [ ! -s "$WK/viral_r238.dmnd" ]; then
  step "makedb viral"
  "$D" makedb --in "$S/refseq/viral.1.protein.faa.gz" -d "$WK/viral_r238" \
    --quiet --threads "$THREADS"
fi
ln -sf "$S/cmp/sprot_name.dmnd" "$WK/sprot_name.dmnd"
blastx_arm () {
  local arm=$1 q=$2
  if [ ! -s "$WK/hits/viral_$arm.tsv" ]; then
    step "blastx $arm vs viral"
    "$D" blastx --db "$WK/viral_r238" --query "$q" --out "$WK/hits/viral_$arm.tsv" \
      $FMT --evalue 10 --sensitive --max-target-seqs 0 --quiet --threads "$THREADS"
  fi
  if [ ! -s "$WK/hits/cell_$arm.tsv" ]; then
    step "blastx $arm vs sprot"
    "$D" blastx --db "$WK/sprot_name" --query "$q" --out "$WK/hits/cell_$arm.tsv" \
      $FMT --evalue 10 --sensitive --quiet --threads "$THREADS"
  fi
}
blastx_arm panel_genomes "$WK/panel/panel_genomes.fna"
blastx_arm panel_fragments "$WK/panel/panel_fragments.fna"
blastx_arm shuffled_s1 "$WK/panel/shuffled_s1.fna"
if [ ! -s "$WK/hits/panel_cds_blastp.tsv" ]; then
  step "blastp panel CDS vs viral"
  "$D" blastp --db "$WK/viral_r238" --query "$WK/panel/panel_cds.faa" \
    --out "$WK/hits/panel_cds_blastp.tsv" $FMT --evalue 10 --sensitive \
    --max-target-seqs 0 --quiet --threads "$THREADS"
fi
if [ ! -s "$WK/witness_vs_sprot.tsv" ]; then
  step "witness subjects"
  H=""
  for f in "$WK"/hits/viral_*.tsv; do H="$H --hits $f"; done
  python3 -I experiments/witness_subjects.py \
    --viral-faa "$S/refseq/viral.1.protein.faa.gz" $H \
    --out "$WK/witness_subjects.faa" --census "$WK/witness_census.json"
  "$D" blastp --db "$WK/sprot_name" --query "$WK/witness_subjects.faa" \
    --out "$WK/witness_vs_sprot.tsv" $FMT --evalue 10 --sensitive --quiet \
    --threads "$THREADS"
fi
echo STAGE_RNA_DONE

# ---- 5. the measurement ---------------------------------------------------------------
mkdir -p "$RESULTS"
python3 -I experiments/rna_only_scope.py \
  --sets "$S/sets" --protein "$S/out_r222" --rivals "$S/out_plasmid" \
  --subject-cellular "$S/work_protein/witness_vs_sprot.tsv" \
  --viral-faa "$S/refseq/viral.1.protein.faa.gz" \
  --catalog "$S/work/viral_r222.tsv" --catalog "$S/work/viral_r238.tsv" \
  --nodes-dmp "$S/db/nodes.dmp" \
  --gate results/mobile_gene_gate/mobile_gene_gate_plasmid_s1.json \
  --tiers results/plasmid_ambiguity/tiers.tsv \
  --genomad-committed results/public_bench/tools_cmp_s1.json \
  --arm neg_plasmid_b1500 --arm nonrefseq_dsDNAphage_b1500 \
  --arm nonrefseq_RNA --arm nonrefseq_RNA_b1500 --arm timesplit_whole \
  --arm neg_plasmid_b1500_shuffled --arm nonrefseq_RNA_b1500_shuffled \
  --expect neg_plasmid_b1500:377/188/137/107 \
  --expect nonrefseq_dsDNAphage_b1500:260/245/238/236 \
  --panel-dir "$W/panel" --panel-cds-hits "$W/hits/panel_cds_blastp.tsv" \
  --tier-subject-cellular "$W/witness_vs_sprot.tsv" \
  --tier-arm panel_genomes="$W/hits/viral_panel_genomes.tsv,$W/hits/cell_panel_genomes.tsv" \
  --tier-arm panel_fragments="$W/hits/viral_panel_fragments.tsv,$W/hits/cell_panel_fragments.tsv" \
  --tier-arm shuffled_s1="$W/hits/viral_shuffled_s1.tsv,$W/hits/cell_shuffled_s1.tsv" \
  --expect-tier panel_genomes:160/152/149/145/116 \
  --production-evidence results/prod_SRR34217566/run_s1/removal_evidence.tsv \
  --production-shipped-calls results/tool_adjudication/hapax_shipped_calls.txt \
  --out "$RESULTS" --seed 1

python3 -I experiments/rna_only_scope_tables.py --manifest "$RESULTS/rna_only_scope_s1.json" \
  --out "$RESULTS/TABLES.md"
