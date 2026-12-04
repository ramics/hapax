#!/bin/bash
# geNomad on its reduced (42,098-profile) marker set, which is the only configuration this
# 15 GB container can hold: the full 227,897-profile index does not allocate here.
set -xeuo pipefail
export MAMBA_ROOT_PREFIX=/opt/mm/root
G="/opt/mm/bin/micromamba run -p /opt/mm/envs/gn genomad"
BENCH=${BENCH:-/home/user/bench}
DB=$BENCH/db/genomad_db
cd "$BENCH"
run () {  # run <input fasta> <outdir>
  local in=$1 out=$2
  rm -rf "$out"
  local t0=$SECONDS
  $G annotate --use-minimal-db --threads 4 "$in" "$out" "$DB"
  $G find-proviruses --threads 4 "$in" "$out" "$DB"
  $G marker-classification "$in" "$out" "$DB"
  $G nn-classification "$in" "$out"
  $G aggregated-classification "$in" "$out"
  $G summary "$in" "$out"
  echo "TIMING $out $((SECONDS-t0))s"
}
run work/panel_ladder.fa gn_panel_mini
run ${HAPAX:-/home/user/hapax}/results/holdout_cascade/holdout_contigs.fa gn_holdout_mini
run work/all.fa gn_all_mini
run work/shuffled.fa gn_shuf_mini
echo ALL_DONE
