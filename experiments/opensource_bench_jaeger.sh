#!/bin/bash
# Jaeger 1.26.5, the homology-free arm: a CNN over 2,000 nt windows with its weights
# bundled, no database at all.
#
# TWO OPERATING POINTS, because its default one hides most of this assembly. Jaeger scores
# nothing shorter than --fsize (default 2,000), so the default arm answers about 658 of
# 45,180 contigs and its table looks complete. Lowering --min-len alone does NOT fix that:
# below --fsize the legacy path logs `--min-len < --fsize is not supported ... using
# --min-len=2000` and runs anyway, and the two runs' tables came out byte-identical, which
# is how it was caught. The relaxed arm lowers the window too.
set -xeuo pipefail
BENCH=${BENCH:-/home/user/bench}
HAPAX=${HAPAX:-/home/user/hapax}
J="$BENCH/jaegerenv/bin/jaeger"
W=$BENCH/work
cd "$BENCH"
run () {  # run <label> <fasta> [extra flags...]
  local label=$1 fa=$2; shift 2
  rm -rf "jaeger_$label"
  $J predict -i "$fa" -o "jaeger_$label" "$@"
}
RELAXED=(--fsize 500 --stride 400 --min-len 500)
run panel          $W/panel_ladder.fa
run holdout        $HAPAX/results/holdout_cascade/holdout_contigs.fa
run all_default    $W/all.fa
run shuf_default   $W/shuffled.fa
run all_f500       $W/all.fa      "${RELAXED[@]}"
run shuf_f500      $W/shuffled.fa "${RELAXED[@]}"
# The trap arm: --min-len alone, kept so the override is on the record rather than asserted.
run all_ml500      $W/all.fa      --min-len 500
run shuf_ml500     $W/shuffled.fa --min-len 500
echo JAEGER_ALL_DONE
