#!/usr/bin/env bash
# Every invocation behind results/dna_arm/, in order.
#
# WHY THIS FILE EXISTS. Same reason as experiments/viral_calls_run.sh: which output
# directory is which arm has to be on the record rather than in a shell history, and this
# run has fourteen of them - four tools at two or three settings each, plus six index tiers.
# IT ASSUMES A FRESH $WORK: nothing here removes a previous run's directory, so a re-run
# into a used work directory would nest outputs rather than replace them.
#
# WHAT IT NEEDS STAGED, with what was measured while staging it:
#   * DIAMOND 2.1.10, RefSeq viral `viral.1.protein.faa.gz` (722,823 proteins).
#   * The 40 panel genomes and their CDS translations by efetch: 40 and 2,141 records.
#     NCBI efetch answers this container - CLAUDE.md's "cannot reach NCBI" is about SRA.
#   * geNomad 1.9 with its 1.4 GB database, `genomad_db.index` sha256 0a34d3ec..., the same
#     hash both earlier machines recorded, so a full-set against reduced-set comparison
#     differs in the marker set and in nothing else.
#   * Jaeger 1.26.5 and VirSorter2 2.2.2 with its 9.8 GB database. Traps in TOOLS.md.
#
# THE THING TOOLS.md GETS WRONG AND THIS RUN CORRECTS. It records that geNomad's full
# 227,897-profile index "does not allocate in 15 GB" and that `--split` does not help
# because mmseqs does not split a profile TARGET. Both true, and both about mmseqs's own
# flag. geNomad's `--splits` reaches the same ceiling from somewhere else - its help
# says only "split the data for the MMseqs2 search" and does not say which side, so
# neither does this comment: at `--splits 8` the full set
# holds at ~6 GB resident in this 15 GB container and writes one prefilter_db_tmp per
# split. So the full-marker arm - the one geNomad reading the published report never had
# per nucleic-acid type - runs here, and no instance is launched for it.
#
# TWO TRAPS WORTH THE LINES.
#   * `genomad find-proviruses` writes a SECOND aggregated table,
#     `*_provirus_aggregated_classification.tsv`, one row per excised region rather than
#     per input sequence. The shared parser's "expected one aggregated table" check fires
#     on any arm with a tailed phage in it, which is why nothing caught it on a 9-RNA
#     panel. The parser excludes it by name and keeps the check, because counting region
#     rows as the `scored` census would inflate the denominator with regions.
#   * `--relaxed` is a `summary` preset and `summary` is the only module it touches, so the
#     expensive modules run ONCE and the default reading's summary directory is MOVED aside
#     before the second summary is written. Re-running annotate for a summary flag would
#     put two different searches behind one comparison.
set -euo pipefail
S=${STAGE:-/home/user/stage}
W=${WORK:-/home/user/wk/dna}
HAPAX=${HAPAX:-/home/user/hapax}
cd "$HAPAX"
VSGROUPS=dsDNAphage,ssDNA,RNA,NCLDV,lavidaviridae
OF=$(python3 -c "import sys;sys.path.insert(0,'experiments');import search_hits;print(' '.join(search_hits.outfmt_args(diamond=True)))")

# ---- 0. the panel's sequence, fetched from the accessions experiments/dna_panel.json
#         declares, so the forty genomes are a function of the declaration and not of a
#         list in a work directory. Checked: this writes both files byte-identical to the
#         ones every arm below was run against (md5 424851a998d4 and 095fc3ce37d8), which
#         is the cheap reproduction CLAUDE.md asks for rather than a claim of one.
python3 -I experiments/dna_panel_fetch.py \
  --out-genomes "$W/panel40.fa" --out-cds-aa "$W/panel40_cds_aa.fa" \
  --manifest "$W/panel40_fetch.json"

# ---- 1. the arms: the ladder, the shuffled null, the VirSorter2 rung subset, and the
#         2,000-contig real-background sample. The background arm's membership comes from
#         viral_call_arms.background_arms, imported, so it is decided by the NUCLEOTIDE
#         routes alone and the protein route being tested can fire on it. The version of
#         that arm which could not fail is recorded in results/viral_calls/.
python3 -I experiments/dna_arm.py build --out "$W/arms" --panel "$W/panel40.fa" --seed 1

# ---- 2. the removal tiers. The panel's own proteins against the index first, because an
#         identity tier is defined by that table.
"$S/diamond" blastp --db "$S/viral" --query "$W/panel40_cds_aa.fa" \
  --out "$W/panel_vs_index.tsv" --threads 4 $OF \
  --max-target-seqs 5000 --evalue 1e-3 --very-sensitive --quiet
python3 -I experiments/dna_arm.py tiers --out "$W/idx" \
  --index-fasta "$S/viral.1.protein.faa.gz" --panel-cds-aa "$W/panel40_cds_aa.fa" \
  --hits "$W/panel_vs_index.tsv" --diamond "$S/diamond"

# ---- 3. hapax's protein tier, every tier, at the production operating point.
for t in none self id90 id70 id50 id30; do
  db="$W/idx/index_$t"; [ "$t" = none ] && db="$S/viral"
  "$S/diamond" blastx --db "$db" --query "$W/arms/panel_ladder.fa" \
    --out "$W/hits_panel_$t.tsv" --threads 4 $OF \
    --max-target-seqs 25 --evalue 10 --sensitive --quiet
done
for t in none self id50; do
  db="$W/idx/index_$t"; [ "$t" = none ] && db="$S/viral"
  "$S/diamond" blastx --db "$db" --query "$W/arms/background.fa" \
    --out "$W/hits_background_$t.tsv" --threads 4 $OF \
    --max-target-seqs 25 --evalue 10 --sensitive --quiet
done
# hapax's own most sensitive point: --very-sensitive rather than --sensitive.
for t in none self; do
  db="$W/idx/index_$t"; [ "$t" = none ] && db="$S/viral"
  for a in panel_ladder background; do
    n=panel; [ "$a" = background ] && n=background
    "$S/diamond" blastx --db "$db" --query "$W/arms/$a.fa" \
      --out "$W/hits_${n}_vs_$t.tsv" --threads 4 $OF \
      --max-target-seqs 25 --evalue 10 --very-sensitive --quiet
  done
done

# ---- 4. Jaeger, three settings. The first two are the published pair, which move only the
#         window; the third moves --rc and --pc, its actual decision thresholds, which no
#         published run in this repo has touched.
for a in panel background; do
  fa="$W/arms/panel_ladder.fa"; [ "$a" = background ] && fa="$W/arms/background.fa"
  "$S/jaegervenv/bin/jaeger" predict -i "$fa" -o "$W/jgdef_$a" --cpu
  "$S/jaegervenv/bin/jaeger" predict -i "$fa" -o "$W/jgrelax_$a" \
    --fsize 500 --stride 400 --min-len 500 --cpu
  "$S/jaegervenv/bin/jaeger" predict -i "$fa" -o "$W/jgsens_$a" \
    --fsize 500 --stride 400 --min-len 500 --dynamic-stride --rc 0 --pc 0.01 --cpu
done

# ---- 5. geNomad, reduced marker set and full marker set, each read twice.
export PATH="$S/env_genomad/bin:$PATH"
G="$S/env_genomad/bin/genomad"; DB="$S/gdb/genomad_db"
for set_spec in "red:--use-minimal-db" "full:--splits 8"; do
  tag=${set_spec%%:*}; flag=${set_spec#*:}
  for a in panel background; do
    fa="$W/arms/panel_ladder.fa"; stem=panel_ladder
    if [ "$a" = background ]; then fa="$W/arms/background.fa"; stem=background; fi
    o="$W/gn_${tag}_$a"; mkdir -p "$o"
    # The six modules by hand: `--use-minimal-db` exists on `annotate` and not on
    # `end-to-end`, and `--cleanup` exists on `annotate` and `find-proviruses` and on none
    # of the four after them - geNomad answers "No such option" and exits, which under
    # `&&` chaining leaves two of six modules' outputs and no aggregated table.
    "$G" annotate $flag -t 4 "$fa" "$o" "$DB"
    "$G" find-proviruses -t 4 "$fa" "$o" "$DB"
    "$G" marker-classification -t 4 "$fa" "$o" "$DB"
    "$G" nn-classification "$fa" "$o"
    "$G" aggregated-classification "$fa" "$o"
    "$G" summary "$fa" "$o"
    r="$W/gn_${tag}relax_$a"
    cp -r "$o" "$r"
    # The default reading's summary directory is moved OUT of the copied tree, not aside
    # within it: the shared parser globs `*_virus_summary.tsv` recursively, so a stale copy
    # anywhere under $r makes it refuse with "expected one virus summary" - which is the
    # check working, and the reason this line names a destination outside $r.
    mkdir -p "$W/stale"
    mv "$r/${stem}_summary" "$W/stale/${tag}_${a}_default_summary"
    "$G" summary --relaxed "$fa" "$r"
  done
done

# ---- 5b. geNomad at its sensitivity knob, `annotate -s`, which the published comparison
#          never moved. The default is 4.2; 7.5 is the highest value geNomad's own
#          documentation names. This is its genuinely best documented configuration and
#          nothing in this repo had measured it.
#
#          THE SPLITS ARE NOT A PERFORMANCE SETTING HERE. `-s 7.5` widens mmseqs' candidate
#          set, so memory scales with the query pass: on the full marker set at
#          `--splits 8` mmseqs was OOM-killed at 13.6 GB resident, and on the reduced set
#          at `--split 0` it asked for 26.8 GB. The run did not stop. `find-proviruses`
#          and `marker-classification` logged "genes.tsv was not found" and exited, the
#          four modules after them ran, and `genomad summary` printed "Using scores from
#          nn-classification. Gene-based filters will not be applied" and reported 1,098
#          viruses from the neural network alone - a complete, plausible, gene-free result
#          with no non-zero exit anywhere. What caught it was `parse_genomad` refusing for
#          want of an aggregated table. Those first directories are in `$W/stale/` and no
#          label in dna_arm_report.sh points at them. `--splits 48` completes.
for set_spec in "red75s:--use-minimal-db --splits 8" "full75:--splits 48"; do
  tag=${set_spec%%:*}; flag=${set_spec#*:}
  for a in background panel; do
    fa="$W/arms/panel_ladder.fa"; stem=panel_ladder
    if [ "$a" = background ]; then fa="$W/arms/background.fa"; stem=background; fi
    o="$W/gn_${tag}_$a"; mkdir -p "$o"
    "$G" annotate $flag -s 7.5 -t 4 "$fa" "$o" "$DB"
    # The guard the first attempt did not have: no genes table means the four modules
    # below would run and summarise from the neural network alone.
    test -f "$o/${stem}_annotate/${stem}_genes.tsv" || { echo "NO_GENES $tag $a"; continue; }
    "$G" find-proviruses -t 4 "$fa" "$o" "$DB"
    "$G" marker-classification -t 4 "$fa" "$o" "$DB"
    "$G" nn-classification "$fa" "$o"
    "$G" aggregated-classification "$fa" "$o"
    "$G" summary "$fa" "$o"
  done
done
# and the relaxed reading of the full set at -s 7.5, reusing those modules (summary is a
# preset over work already done), with the default summary moved outside the copied tree.
for a in background panel; do
  fa="$W/arms/panel_ladder.fa"; stem=panel_ladder
  if [ "$a" = background ]; then fa="$W/arms/background.fa"; stem=background; fi
  r="$W/gn_full75relax_$a"; rm -rf "$r"; cp -r "$W/gn_full75_$a" "$r"
  mkdir -p "$W/stale"; mv "$r/${stem}_summary" "$W/stale/full75relax_${a}_default_summary"
  "$G" summary --relaxed "$fa" "$r"
done

# ---- 6. VirSorter2, r00 + r20 + the shuffled null only. Amendment 1 of the declaration:
#         ~273 s per Mbp against a 49 MB ladder is ~7.5 h for six rungs at two settings, so
#         the rungs it gets are the control and the operating point, and its r30/r40 stay
#         as results/bench_matched/ measured them. `VSGROUPS`, not `GROUPS`: GROUPS is a
#         readonly special array in bash and the assignment fails silently.
export PATH="$S/env_vs2/bin:$PATH"
for spec in "vs2def_panel:$W/arms/vs2_subset.fa:--min-score 0.5" \
            "vs2sens_panel:$W/arms/vs2_subset.fa:--min-score 0 --min-length 0 --viral-gene-enrich-off" \
            "vs2def_background:$W/arms/background.fa:--min-score 0.5" \
            "vs2sens_background:$W/arms/background.fa:--min-score 0 --min-length 0 --viral-gene-enrich-off"; do
  name=${spec%%:*}; rest=${spec#*:}; fa=${rest%%:*}; flags=${rest#*:}
  "$S/env_vs2/bin/virsorter" run -w "$W/$name" -i "$fa" -j 4 \
    --include-groups "$VSGROUPS" $flags --use-conda-off all
done

# ---- 7. the realised-identity axis: every rung against the panel's OWN CDS translations,
#         so a rung is labelled by distance to the unmutated original rather than to
#         whatever relative a database happened to offer.
"$S/diamond" makedb --in "$W/panel40_cds_aa.fa" -d "$W/panel_prots" --quiet
"$S/diamond" blastx --db "$W/panel_prots" --query "$W/arms/panel_ladder.fa" \
  --out "$W/h_panel_own.tsv" --threads 4 $OF \
  --max-target-seqs 5 --evalue 10 --sensitive --quiet

# ---- 8. the report, then the tables. Generated, never typed.
bash experiments/dna_arm_report.sh
