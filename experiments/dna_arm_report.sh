#!/usr/bin/env bash
# The report and the tables, split out of dna_arm_run.sh so a re-read of finished arms does
# not re-run them. Every label here is a row in results/dna_arm/TABLES.md.
set -euo pipefail
W=${WORK:-/home/user/wk/dna}
HAPAX=${HAPAX:-/home/user/hapax}
cd "$HAPAX"
python3 -I experiments/dna_arm.py report --out results/dna_arm \
  --panel-rows "$W/arms/panel_rows.tsv" --panel-identity-hits "$W/h_panel_own.tsv" \
  --background-members "$W/arms/background_members.txt" \
  --coverage-hits "$W/panel_vs_index.tsv" --panel-cds-aa "$W/panel40_cds_aa.fa" \
  --genes-tsv "$W/gn_full_panel/panel_ladder_annotate/panel_ladder_genes.tsv" \
  --hapax "hapax_none:50=$W/hits_panel_none.tsv" \
  --hapax "hapax_self:50=$W/hits_panel_self.tsv" \
  --hapax "hapax_id90:50=$W/hits_panel_id90.tsv" \
  --hapax "hapax_id70:50=$W/hits_panel_id70.tsv" \
  --hapax "hapax_id50:50=$W/hits_panel_id50.tsv" \
  --hapax "hapax_id30:50=$W/hits_panel_id30.tsv" \
  --hapax "hapax_none_vsens:40=$W/hits_panel_vs_none.tsv" \
  --hapax "hapax_self_vsens:40=$W/hits_panel_vs_self.tsv" \
  --tool "jaeger_defaults|jaeger:panel=$W/jgdef_panel" \
  --tool "jaeger_defaults|jaeger:background=$W/jgdef_background" \
  --tool "jaeger_relaxed|jaeger:panel=$W/jgrelax_panel" \
  --tool "jaeger_relaxed|jaeger:background=$W/jgrelax_background" \
  --tool "jaeger_sensitive|jaeger:panel=$W/jgsens_panel" \
  --tool "jaeger_sensitive|jaeger:background=$W/jgsens_background" \
  --tool "genomad_reduced|genomad:panel=$W/gn_red_panel" \
  --tool "genomad_reduced|genomad:background=$W/gn_red_background" \
  --tool "genomad_reduced_relaxed|genomad:panel=$W/gn_redrelax_panel" \
  --tool "genomad_reduced_relaxed|genomad:background=$W/gn_redrelax_background" \
  --tool "genomad_full|genomad:panel=$W/gn_full_panel" \
  --tool "genomad_full|genomad:background=$W/gn_full_background" \
  --tool "genomad_full_relaxed|genomad:panel=$W/gn_fullrelax_panel" \
  --tool "genomad_full_relaxed|genomad:background=$W/gn_fullrelax_background" \
  --tool "genomad_full_s75|genomad:panel=$W/gn_s75_panel" \
  --tool "genomad_full_s75|genomad:background=$W/gn_s75_background" \
  --tool "genomad_full_s75_relaxed|genomad:panel=$W/gn_s75relax_panel" \
  --tool "genomad_full_s75_relaxed|genomad:background=$W/gn_s75relax_background" \
  --tool "virsorter2_default|virsorter2:panel=$W/vs2def_panel" \
  --tool "virsorter2_default|virsorter2:background=$W/vs2def_background" \
  --tool "virsorter2_sensitive|virsorter2:panel=$W/vs2sens_panel" \
  --tool "virsorter2_sensitive|virsorter2:background=$W/vs2sens_background" \
  --contest "hapax_none=$W/hits_panel_none.tsv,$W/hits_background_none.tsv" \
  --contest "hapax_self=$W/hits_panel_self.tsv,$W/hits_background_self.tsv" \
  --contest "hapax_id50=$W/hits_panel_id50.tsv,$W/hits_background_id50.tsv" \
  --contest-cellular "$W/hits_panel_sprotnv.tsv,$W/hits_background_sprotnv.tsv" \
  --seed 1
python3 -I experiments/dna_arm_tables.py --result results/dna_arm/dna_arm_s1.json \
  --out results/dna_arm/TABLES.md \
  --order hapax_none,hapax_self,hapax_id90,hapax_id70,hapax_id50,hapax_id30,hapax_none_vsens,hapax_self_vsens,genomad_full,genomad_full_s75,genomad_full_relaxed,genomad_full_s75_relaxed,genomad_reduced,genomad_reduced_relaxed,virsorter2_default,virsorter2_sensitive,jaeger_defaults,jaeger_relaxed,jaeger_sensitive
