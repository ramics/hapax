#!/usr/bin/env bash
# Every invocation behind results/viral_calls/ and results/bench_matched/, in order.
#
# WHY THIS FILE EXISTS. The directory layout is the only thing standing between a run and a
# census of the wrong arm - the lesson `experiments/opensource_bench_report.sh` was written
# for - and three of the arms here are new, so which output directory is which arm has to be
# on the record rather than in a shell history.
#
# WHAT IT NEEDS STAGED, with the facts measured while staging it:
#   * DIAMOND 2.1.10 (TOOLS.md's pin).
#   * RefSeq viral `viral.1.protein.faa.gz`, 722,823 proteins - the count every other
#     results/ directory records for the index the production run searched. The other three
#     parts of that release path do not exist and answer with an HTML 404 that gzip rejects.
#   * UniProt Swiss-Prot `uniprot_sprot.fasta.gz`, 576,073 sequences at the 2026-12-04
#     release. It is the CELLULAR side of the share field and the second index of the run
#     whose config declared two and whose stage searched one (results/redefine_pile/).
#   * NCBI `taxdump.tar.gz` - nodes.dmp only - to split the Kraken2 background arm into
#     agreement and false calls. Without it that arm is an upper bound, by name.
#   * The twelve ladder genomes and their CDS translations by efetch, 12 and 157 records,
#     both counts matching `results/opensource_bench/arms_manifest_s1.json`.
#   * geNomad 1.9 with its 1.4 GB database (reduced marker set; the full 227,897-profile
#     index does not allocate in 15 GB), Jaeger 1.26.5, VirSorter2 2.2.2 with its 9.8 GB
#     database. Install traps are in TOOLS.md.
#
# ONE TRAP WORTH THE LINE, because it cost two restarts here: `GROUPS` is a readonly special
# array in bash. `GROUPS=dsDNAphage,...` fails silently and `$GROUPS` expands to `0`, so
# VirSorter2 was handed `--include-groups 0`, refused it with a CRITICAL line, and then ran
# anyway to a snakemake MissingInputException four frames down. The variable here is
# VSGROUPS.
set -euo pipefail
S=${STAGE:-/home/user/stage}
W=${WORK:-/home/user/wk}
HAPAX=${HAPAX:-/home/user/hapax}
cd "$HAPAX"
VSGROUPS=dsDNAphage,ssDNA,RNA,NCLDV,lavidaviridae

# ---- 1. the arms. `--rates extended` adds the 50/60/70% rungs; the default six are what
# results/opensource_bench/ reports and stay the default so its commands reproduce.
python3 -I experiments/opensource_bench.py --out "$W/arms" --seed 1
python3 -I experiments/opensource_bench.py --out "$W/arms" --panel "$W/panel.fa" \
  --seed 1 --rates extended

# ---- 2. the two real-background arms, from the production run's own evidence table.
#         Membership is decided by the NUCLEOTIDE routes alone, so the protein route being
#         tested can fire on both and the control can fail.
python3 -I experiments/viral_call_arms.py --out "$W/arms_out" --members "$W/arms" \
  --hits viral="$W/h_viral.tsv" --hits sprot="$W/h_sprot.tsv" \
  --nodes-dmp "$S/taxdump/nodes.dmp" --seed 1

# ---- 3. the call list out of each committed evidence table, which is the fix applied to
#         runs already on disk.
python3 -I experiments/viral_calls.py \
  --evidence results/prod_SRR34217566/run_s1/removal_evidence.tsv --out "$W/vc_prod"
python3 -I experiments/viral_calls.py \
  --evidence results/holdout_cascade/removal_evidence.tsv --out "$W/vc_holdout"

# ---- 4. the viral share. --max-target-seqs 25, because the field is a UNION over subjects
#         and a one-target search cannot form one.
python3 -I experiments/viral_share.py --out "$W/share" --seed 1 \
  --arm library="$W/m_viral_contigs.tsv,$W/m_sprot_contigs.tsv" \
  --arm background_rrna="$W/m_viral_background_rrna.tsv,$W/m_sprot_background_rrna.tsv" \
  --arm background_taxonomic="$W/m_viral_background_taxonomic.tsv,$W/m_sprot_background_taxonomic.tsv" \
  --arm panel="$W/m_viral_panel_ladder.tsv,$W/m_sprot_panel_ladder.tsv"

# ---- 5. the tools, on the SAME arms. Each at the operating point results/opensource_bench/
#         established as its fair one: Jaeger's window lowered with its length floor,
#         geNomad's reduced marker set, VirSorter2's five groups rather than its default two.
for a in panel_ladder background_rrna background_taxonomic; do
  "$S/jaegervenv/bin/jaeger" predict -i "$W/arms/$a.fa" -o "$W/jg_$a" \
    --fsize 500 --stride 400 --min-len 500
done
export PATH="$S/env_genomad/bin:$PATH"
G="$S/env_genomad/bin/genomad"; DB="$S/gdb/genomad_db"
for a in panel_ladder background_rrna background_taxonomic; do
  o="$W/gn_$a"; mkdir -p "$o"
  # The six modules by hand: `--use-minimal-db` exists on `annotate` and not on
  # `end-to-end`. And `--cleanup` exists on `annotate` and `find-proviruses` and NOT on the
  # four after them - geNomad answers "No such option" and exits, which with `&&` chaining
  # leaves a directory holding two of six modules' outputs and no aggregated table. The
  # shared parser raising "expected one aggregated table ... found []" is what caught it,
  # which is the argument for a parser that refuses rather than returning an empty frame.
  "$G" annotate --use-minimal-db -t 4 "$W/arms/$a.fa" "$o" "$DB"
  "$G" find-proviruses -t 4 "$W/arms/$a.fa" "$o" "$DB"
  "$G" marker-classification -t 4 "$W/arms/$a.fa" "$o" "$DB"
  "$G" nn-classification "$W/arms/$a.fa" "$o"
  "$G" aggregated-classification "$W/arms/$a.fa" "$o"
  "$G" summary "$W/arms/$a.fa" "$o"
done
# VirSorter2 is two orders of magnitude per contig slower than anything else here, so the
# background arms are its own >= 1,500 nt length regime rather than the whole arm. Its
# PANEL run is the ladder column results/opensource_bench/ records as absent because the
# operator killed it; it is run here.
export PATH="$S/env_vs2/bin:$PATH"
for spec in bg_rrna_ge1500:background_rrna_ge1500 \
            bg_taxo_ge1500:background_taxonomic_ge1500 panel:panel_ladder; do
  name=${spec%%:*}; fa=${spec##*:}
  "$S/env_vs2/bin/virsorter" run -w "$W/vs2_$name" -i "$W/arms/$fa.fa" -j 4 \
    --include-groups "$VSGROUPS" --min-score 0.5 --use-conda-off all
done

# ---- 6. the cascade's protein tier on the same arms, and the held-out index on the ladder.
python3 -I experiments/opensource_bench_protein_tier.py \
  --work "$W/pt_work" --out "$W/pt" --db "$S/viral" --diamond "$S/diamond" \
  --threads 4 --seed 1 \
  --arm panel="$W/arms/panel_ladder.fa" \
  --arm bg_rrna="$W/arms/background_rrna.fa" \
  --arm bg_taxo="$W/arms/background_taxonomic.fa"
python3 -I experiments/opensource_bench_protein_tier.py \
  --work "$W/pt_work" --out "$W/pt_heldout" --db "$S/viral" --diamond "$S/diamond" \
  --threads 4 --seed 1 --index-fasta "$S/viral.1.protein.faa.gz" \
  --panel-cds-aa "$W/panel_cds_aa.fa" --arm panel="$W/arms/panel_ladder.fa"

# ---- 7. the comparison. The realised-identity axis comes from the ladder searched against
#         the panel's OWN CDS translations, so it is distance to the unmutated original and
#         not to whatever relative a database offered.
"$S/diamond" makedb --in "$W/panel_cds_aa.fa" -d "$W/panel_prots" --quiet
# shellcheck disable=SC2046
"$S/diamond" blastx --db "$W/panel_prots" --query "$W/arms/panel_ladder.fa" \
  --out "$W/h_panel_own.tsv" --threads 4 \
  $(python3 -c "import sys;sys.path.insert(0,'experiments');import search_hits;print(' '.join(search_hits.outfmt_args(diamond=True)))") \
  --max-target-seqs 5 --evalue 10 --sensitive --quiet

python3 -I experiments/matched_specificity.py --out "$W/ms" --members "$W/arms" \
  --panel-rows "$W/arms/panel_rows.tsv" --panel-identity-hits "$W/h_panel_own.tsv" \
  --hapax-hits panel="$W/pt/hits_panel.tsv" \
  --hapax-hits background_rrna="$W/pt/hits_bg_rrna.tsv" \
  --hapax-hits background_taxonomic="$W/pt/hits_bg_taxo.tsv" \
  --tool jaeger:panel="$W/jg_panel_ladder" \
  --tool jaeger:background_rrna="$W/jg_background_rrna" \
  --tool jaeger:background_taxonomic="$W/jg_background_taxonomic" \
  --tool genomad:panel="$W/gn_panel_ladder" \
  --tool genomad:background_rrna="$W/gn_background_rrna" \
  --tool genomad:background_taxonomic="$W/gn_background_taxonomic" \
  --tool virsorter2:panel="$W/vs2_panel" \
  --tool virsorter2:background_rrna_ge1500="$W/vs2_bg_rrna_ge1500" \
  --tool virsorter2:background_taxonomic_ge1500="$W/vs2_bg_taxo_ge1500" \
  --tool "protein_tier_heldout|protein_tier:panel=$W/pt_heldout#panel" \
  --seed 1
