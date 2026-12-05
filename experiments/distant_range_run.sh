#!/usr/bin/env bash
# The distant-range test's tool passes. Read experiments/distant_range.json first.
#
# WHY EVERY ARM IS ONE CONCATENATED FASTA PER TOOL SETTING. This experiment has no ladder,
# so each tool sees the 160 real genomes, five dinucleotide-shuffled nulls of them, and two
# real non-viral background arms - eight files. Every one of these tools decides PER
# SEQUENCE: geNomad scores a contig from its own genes, VirSorter2 classifies a contig, and
# Jaeger is an argmax over windows of a contig. None of them computes a corpus-level
# statistic, so running one 44 MB concatenation and splitting the output by sequence name is
# the same measurement as eight runs, at an eighth of the start-up and database-load cost.
# That is checked, not assumed: the names are made unique by construction and the splitter
# refuses if any output row cannot be assigned to exactly one arm.
#
# WHY NOT --relaxed OR --min-score 0. Both lift retention and their shuffled null together -
# geNomad --relaxed calls 60.5% of shuffled sequence viral, VirSorter2's open settings 91.0%
# (SPEC 11.22) - so they buy nothing and are declared dead. The one free sensitivity knob
# `results/dna_arm/` found is `genomad annotate -s 7.5`, and it is used here.
#
# THE -s GUARD IS NOT OPTIONAL. `-s 7.5` degrades SILENTLY when mmseqs is OOM-killed: the run
# does not stop, find-proviruses and marker-classification each log "genes.tsv was not found"
# and exit, and `genomad summary` prints a complete, plausible, gene-free result from the
# neural network alone with no non-zero exit anywhere. Every geNomad stage below is followed
# by a test for the file the next stage needs.
set -uo pipefail

WK=${WK:-/home/user/wk/dr}
TOOLS=${TOOLS:-/home/user/stage/tools}
DBS=${DBS:-/home/user/stage/dbs}
THREADS=${THREADS:-4}
OUT=$WK/tools
mkdir -p "$OUT"

GENOMAD=$TOOLS/env_genomad/bin/genomad
JAEGER=$TOOLS/venv_jaeger/bin/jaeger
VS2=$TOOLS/env_vs2/bin/virsorter
GENOMAD_DB=$DBS/genomad/genomad_db
VS2_DB=$DBS/vs2/db

# ---------------------------------------------------------------- the combined input
# Order is fixed so the concatenation is reproducible byte for byte.
# The two background arms OVERLAP by construction: the >=1,500 nt arm is drawn from the same
# 7,046-contig set as the 2,000-contig sample, so a contig can be in both. They are reported
# separately from their own membership lists, so the INPUT is their union, deduplicated by
# name. The first version of this concatenation duplicated those contigs and the duplicate
# check below caught it - which is what that check is for: one sequence answering for two
# arms is not a smaller error than a missing one.
ALL=$OUT/all_arms.fna
if [ ! -s "$ALL" ]; then
  cat "$WK/panel_genomes.fna" \
      "$WK/build/shuffled_s1.fna" "$WK/build/shuffled_s2.fna" "$WK/build/shuffled_s3.fna" \
      "$WK/build/shuffled_s4.fna" "$WK/build/shuffled_s5.fna" \
      "$WK/build/background.fa" "$WK/build/background_long.fa" \
    | awk '/^>/ {name=$1; seen=(name in s); s[name]=1} !seen' > "$ALL"
fi
grep -c '>' "$ALL" > "$OUT/all_arms.count"
# A duplicate name would make one sequence answer for two arms, silently.
if [ "$(grep '>' "$ALL" | sort | uniq -d | wc -l)" != "0" ]; then
  echo "FATAL: duplicate sequence names in $ALL" >&2; exit 1
fi

step () { echo "=== $(date -Is) $*"; }

# EACH ENVIRONMENT'S bin GOES ON PATH FOR ITS OWN TOOL, not just the tool's own binary.
# Calling $TOOLS/env_genomad/bin/genomad directly runs geNomad but leaves `mmseqs` off PATH,
# and geNomad then stops with "These dependencies are missing: mmseqs" even though mmseqs is
# installed right beside it; VirSorter2 does the same with `snakemake`, which it shells out
# to. Both failures read as a missing install and are a missing PATH.
run_in_env () { local envdir=$1; shift; PATH="$envdir/bin:$PATH" "$@"; }

# ---------------------------------------------------------------- Jaeger (cheapest first)
# Two settings: its defaults, and the window that lets it score short sequence. --rc/--pc are
# not sensitivity knobs (SPEC 11.24) and are not varied.
if [ ! -s "$OUT/jaeger_default/done" ]; then
  step "jaeger default"
  mkdir -p "$OUT/jaeger_default"
  run_in_env "$TOOLS/venv_jaeger" "$JAEGER" predict -i "$ALL" -o "$OUT/jaeger_default" \
    > "$OUT/jaeger_default.log" 2>&1 && touch "$OUT/jaeger_default/done"
fi
if [ ! -s "$OUT/jaeger_short/done" ]; then
  step "jaeger short-window"
  mkdir -p "$OUT/jaeger_short"
  run_in_env "$TOOLS/venv_jaeger" "$JAEGER" predict -i "$ALL" -o "$OUT/jaeger_short" \
    --fsize 500 --stride 400 --min-len 500 --dynamic-stride \
    > "$OUT/jaeger_short.log" 2>&1 && touch "$OUT/jaeger_short/done"
fi

# ---------------------------------------------------------------- geNomad, full markers
# The six modules by hand, because --splits and --use-minimal-db exist only on `annotate`.
genomad_full () {
  local tag=$1; shift
  local dir=$OUT/genomad_$tag
  mkdir -p "$dir"
  [ -s "$dir/done" ] && return 0
  local stem; stem=$(basename "$ALL"); stem=${stem%.*}
  step "genomad $tag annotate $*"
  run_in_env "$TOOLS/env_genomad" "$GENOMAD" annotate "$ALL" "$dir" "$GENOMAD_DB" \
    -t "$THREADS" "$@" >> "$dir/run.log" 2>&1
  if [ ! -f "$dir/${stem}_annotate/${stem}_genes.tsv" ]; then
    # DO NOT NAME A CAUSE HERE. The first version of this guard asserted that mmseqs had
    # been OOM-killed, and the actual failure the first time it fired was `mmseqs` missing
    # from the environment entirely - the guard was right to stop and wrong about why, which
    # is worse than silence because the log then argues for the wrong fix. The guard's job
    # is that the run stops; the log below says what to read.
    { echo "FATAL: genomad $tag wrote no ${stem}_genes.tsv, so the later modules are NOT run."
      echo "Without it they each exit and \`genomad summary\` still prints a complete,"
      echo "plausible, gene-free result from the neural network alone, with no non-zero exit."
      echo "Read $dir/run.log for the cause: a missing dependency and an OOM-killed mmseqs"
      echo "both land here and need different fixes."; } | tee -a "$dir/run.log" >&2
    return 1
  fi
  # THREE OF THE SIX MODULES TAKE NO DATABASE. `find-proviruses` and
  # `marker-classification` are INPUT OUTPUT DATABASE; `nn-classification`,
  # `aggregated-classification` and `summary` are INPUT OUTPUT, and passing the database to
  # one of those is "Got unexpected extra argument" and a dead run. Driving the six by hand
  # is forced - `--splits` and `--use-minimal-db` exist only on `annotate`, not on
  # `end-to-end` - so each module's own signature has to be respected here.
  for mod in find-proviruses marker-classification; do
    step "genomad $tag $mod"
    run_in_env "$TOOLS/env_genomad" "$GENOMAD" "$mod" "$ALL" "$dir" "$GENOMAD_DB" \
      -t "$THREADS" >> "$dir/run.log" 2>&1 \
      || { echo "FATAL: genomad $tag $mod failed" >&2; return 1; }
  done
  step "genomad $tag nn-classification"
  run_in_env "$TOOLS/env_genomad" "$GENOMAD" nn-classification "$ALL" "$dir" \
    -t "$THREADS" >> "$dir/run.log" 2>&1 \
    || { echo "FATAL: genomad $tag nn-classification failed" >&2; return 1; }
  # AND THE LAST TWO TAKE NO --threads EITHER. Four of the six modules accept -t and
  # `aggregated-classification` and `summary` do not, so one loop over all six cannot
  # exist: passing -t to those two is "No such option '-t'" and a dead run three modules
  # in, after the expensive ones have already succeeded. geNomad's modules do not share a
  # flag set and this script does not pretend they do.
  for mod in aggregated-classification summary; do
    step "genomad $tag $mod"
    run_in_env "$TOOLS/env_genomad" "$GENOMAD" "$mod" "$ALL" "$dir" \
      >> "$dir/run.log" 2>&1 \
      || { echo "FATAL: genomad $tag $mod failed" >&2; return 1; }
  done
  # The summary must have come from the gene table and not from the network alone. geNomad
  # prints "Using scores from nn-classification. Gene-based filters will not be applied" and
  # then reports a complete, plausible virus list - a result with no genes behind it.
  if grep -q "Gene-based filters will not be applied" "$dir/run.log"; then
    echo "FATAL: genomad $tag summarised from the neural network alone, with no gene-based
filters. The virus list it wrote is not the tool's own answer and is not read." >&2
    return 1
  fi
  touch "$dir/done"
}

# Published default first: it is the cheap one, and if the full-marker pass dies overnight
# there is still a geNomad column.
genomad_full minimal --use-minimal-db
genomad_full full --splits 48 -s 7.5

# ---------------------------------------------------------------- VirSorter2
# All five groups the database carries. Its default two are run separately so what the
# default costs is visible - 54 of 110 calls in results/opensource_bench/ sat in the RNA
# group it does not load. One null seed only (amendment 2): ~273 s/Mbp.
VS2_IN=$OUT/vs2_input.fna
if [ ! -s "$VS2_IN" ]; then
  cat "$WK/panel_genomes.fna" "$WK/build/shuffled_s1.fna" \
      "$WK/build/background.fa" "$WK/build/background_long.fa" \
    | awk '/^>/ {name=$1; seen=(name in s); s[name]=1} !seen' > "$VS2_IN"
fi
# VirSorter2 needs its database wired into a config file before `run` will start.
if [ ! -s "$OUT/vs2_config_done" ]; then
  step "virsorter2 config"
  run_in_env "$TOOLS/env_vs2" "$VS2" config --init-source --db-dir="$VS2_DB" \
    > "$OUT/vs2_config.log" 2>&1 \
    && touch "$OUT/vs2_config_done"
fi
vs2_run () {
  local tag=$1 groups=$2
  local dir="$OUT/vs2_$tag"
  # `set -u` plus a `local dir=...` on the same line as other locals made `$dir` unbound in
  # the skip test on some shells; assigning it on its own line and quoting it is the fix.
  if [ -s "$dir/done" ]; then return 0; fi
  mkdir -p "$dir"
  step "virsorter2 $tag ($groups)"
  run_in_env "$TOOLS/env_vs2" "$VS2" run -w "$dir" -i "$VS2_IN" -j "$THREADS" --use-conda-off \
    --include-groups "$groups" --min-score 0.5 --min-length 0 all \
    > "$dir/run.log" 2>&1 && touch "$dir/done"
}
vs2_run all5 dsDNAphage,ssDNA,RNA,NCLDV,lavidaviridae
vs2_run default2 dsDNAphage,ssDNA

step "ALL TOOL PASSES FINISHED"
