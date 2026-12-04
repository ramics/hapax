#!/bin/bash
# VirSorter2 2.2.2, --use-conda-off against an env built from its own vs2.yaml on python
# 3.8 with numpy<1.20 (its pinned sklearn 0.22.1 imports np.float, gone since numpy 1.20,
# which kills every classify step after eight minutes of real work).
#
# ALL FIVE GROUPS, not the default two. VirSorter2's default --include-groups is
# dsDNAphage,ssDNA; a wastewater library's interesting viruses are RNA, so the default
# would hand the tool a handicap and then report the handicapped number. The default-group
# run on the same arm is kept as a separate label so the size of that handicap is measured
# rather than asserted.
set -xeuo pipefail
export MAMBA_ROOT_PREFIX=/opt/mm/root2
V="/opt/mm/bin/micromamba run -p /opt/mm/envs/vs2b virsorter"
BENCH=${BENCH:-/home/user/bench}
W=$BENCH/work
cd "$BENCH"
run () {  # run <label> <fasta> <groups>
  local label=$1 fa=$2 groups=$3 t0=$SECONDS
  rm -rf "vs2_$label"
  if $V run --use-conda-off -w "vs2_$label" -i "$fa" -j 4 --include-groups "$groups" all; then
    echo "TIMING vs2_$label $((SECONDS-t0))s ok"
  else
    echo "TIMING vs2_$label $((SECONDS-t0))s FAILED"
  fi
}
ALL="dsDNAphage,ssDNA,RNA,NCLDV,lavidaviridae"
set +e
run holdout ${HAPAX:-/home/user/hapax}/results/holdout_cascade/holdout_contigs.fa "$ALL"
run panel $W/panel_ladder.fa "$ALL"
run ge1500 $W/ge1500.fa "$ALL"
run ge1500_shuf $W/ge1500_shuffled.fa "$ALL"
run short1500 $W/short1500.fa "$ALL"
run short1500_shuf $W/short1500_shuffled.fa "$ALL"
run ge1500_defaultgroups $W/ge1500.fa "dsDNAphage,ssDNA"
set -e
echo VS2_ALL_DONE
