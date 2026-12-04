#!/usr/bin/env bash
# The one invocation behind every table in results/opensource_bench/: which output directory
# is which arm of which tool. Committed because the directory layout is the only thing
# standing between a run and a census of the wrong arm, and `--covers` is load-bearing -
# VirSorter2 was handed 1,416 contigs of 45,180, and a null divided by the library rather
# than by the arm it mirrors would report a false-call floor thirty times better than the
# one measured.
set -euo pipefail
B=${BENCH:-/home/user/bench}
cd "${HAPAX:-/home/user/hapax}"
python3 experiments/opensource_bench_report.py \
  --work $B/work --out "${1:-results/opensource_bench}" --seed 1 \
  --run jaeger_default:jaeger:$B/jaeger_all_default \
  --run jaeger_f500:jaeger:$B/jaeger_all_f500 \
  --run genomad_reduced:genomad:$B/gn_all_mini \
  --run genomad_full:genomad:$B/ec2/gn_all \
  --run virsorter2:virsorter2:$B/vs2_ge1500 \
  --run virsorter2_short:virsorter2:$B/vs2_short1500 \
  --run virsorter2_defaultgroups:virsorter2:$B/vs2_ge1500_defaultgroups \
  --run protein_tier:protein_tier:$B/protein_tier#all \
  --covers virsorter2=ge1500 \
  --covers virsorter2_defaultgroups=ge1500 \
  --covers virsorter2_short=short1500 \
  --null jaeger_default:jaeger:$B/jaeger_shuf_default \
  --null jaeger_f500:jaeger:$B/jaeger_shuf_f500 \
  --null genomad_reduced:genomad:$B/gn_shuf_mini \
  --null genomad_full:genomad:$B/ec2/gn_shuf \
  --null virsorter2:virsorter2:$B/vs2_ge1500_shuf \
  --null virsorter2_short:virsorter2:$B/vs2_short1500_shuf \
  --null protein_tier:protein_tier:$B/protein_tier#shuffled \
  --null jaeger_default_on_pile:jaeger:$B/jaeger_shuf_default \
  --null jaeger_f500_on_pile:jaeger:$B/jaeger_shuf_f500 \
  --null genomad_reduced_on_pile:genomad:$B/gn_shuf_mini \
  --null genomad_full_on_pile:genomad:$B/ec2/gn_shuf \
  --null protein_tier_on_pile:protein_tier:$B/protein_tier#shuffled \
  --covers jaeger_default_on_pile=pile_redefined \
  --covers jaeger_f500_on_pile=pile_redefined \
  --covers genomad_reduced_on_pile=pile_redefined \
  --covers genomad_full_on_pile=pile_redefined \
  --covers protein_tier_on_pile=pile_redefined \
  --known-positive jaeger:jaeger:$B/jaeger_holdout \
  --known-positive genomad_reduced:genomad:$B/gn_holdout_mini \
  --known-positive genomad_full:genomad:$B/ec2/gn_holdout \
  --known-positive virsorter2:virsorter2:$B/vs2_holdout \
  --known-positive protein_tier:protein_tier:$B/protein_tier#holdout \
  --known-positive protein_tier_heldout_index:protein_tier:$B/protein_tier_heldout#holdout \
  --panel jaeger:jaeger:$B/jaeger_panel \
  --panel genomad_reduced:genomad:$B/gn_panel_mini \
  --panel genomad_full:genomad:$B/ec2/gn_panel \
  --panel protein_tier:protein_tier:$B/protein_tier#panel \
  --panel protein_tier_heldout_index:protein_tier:$B/protein_tier_heldout#panel
