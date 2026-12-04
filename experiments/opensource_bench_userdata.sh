#!/bin/bash
# geNomad against its FULL marker database, which is the one arm of the open-source
# benchmark this container cannot run. No SSH, no SSM, no inbound access: this script is
# the only thing that will happen on the instance, and a second attempt costs another
# launch. Tokens are upper-case names between double at-signs, so every brace is bash's.
#
# WHY THIS NEEDS AN INSTANCE AT ALL, measured 2026-12-04. geNomad's marker search is
# `mmseqs prefilter` against 227,897 profiles, and building that index table asks for more
# memory than the 15 GB container has: it fails in `IndexTable::initMemory` after a minute
# of k-mer counting, with --split and --split-mode 1 making no difference because mmseqs
# does not split a profile target. Twenty GB of swap turned the hard failure into an hour
# of thrashing and then an interrupted system call. The reduced marker set
# (`--use-minimal-db`, 42,098 profiles) does fit, and runs there - but geNomad's own
# documentation says that costs sensitivity, so scoring the tool only on the reduced set
# would hand it a handicap and then report the handicapped number. That is the defect
# `cognate`'s "serve the baseline" note is about, pointed at somebody else's tool.
#
# WHAT IS FATAL AND WHAT IS NOT. The staging is graded, as in `reach_userdata.sh`: the
# environment and the database are fatal, because every arm is scored against them; an
# individual arm failing drops that arm, records why, and lets the rest run. The arms run
# cheapest-first - the ladder and the holdout before the 45,180-contig library and its
# shuffled twin - so a timer that fires early still leaves the two arms that carry the
# head-to-head rather than nothing.
set -xeuo pipefail
mkdir -p /opt/hapax/out /opt/hapax/arms
exec > >(tee /dev/console /opt/hapax/log-userdata.txt) 2>&1
echo "=== hapax opensource-bench run starting $(date -Is) commit @@COMMIT@@ ==="

# First, before anything that can fail.
shutdown -h +@@HARD_STOP_MINUTES@@ &

S3="s3://@@BUCKET@@/@@PREFIX@@"
OUT="$S3/opensource_bench/@@ARMS_SET@@/s@@SEED@@"
LOGS="$OUT/logs"
REGION="@@REGION@@"

finish () {
  local why=$1
  echo "=== finishing: $why $(date -Is) ==="
  aws s3 cp /opt/hapax/ "$LOGS/" --recursive --exclude "*" --include "log-*.txt" \
    --region "$REGION" || echo "=== log upload failed ==="
  aws s3 cp /opt/hapax/out/ "$OUT/" --recursive --region "$REGION" \
    || echo "=== output upload failed ==="
  # Cancel the pending timer first: `shutdown -h now` is a no-op while one is scheduled.
  shutdown -c || true
  shutdown -h now || systemctl --no-block poweroff || halt -p || true
  exit 0
}
trap 'finish "a stage failed"' ERR

# Console output is unreliable, so the log goes to S3 on a timer as well as at the end.
( while true; do
    sleep @@HEARTBEAT_SECONDS@@
    aws s3 cp /opt/hapax/ "$LOGS/" --recursive --exclude "*" --include "log-*.txt" \
      --region "$REGION" || true
    aws s3 cp /opt/hapax/out/ "$OUT/" --recursive --region "$REGION" || true
  done ) &

cd /opt/hapax

echo "=== stage 1: the code payload and the arms (fatal) ==="
aws s3 cp "$S3/code/@@CODE_KEY@@" code.tar.gz --region "$REGION"
mkdir -p /opt/hapax/repo && tar -xzf code.tar.gz -C /opt/hapax/repo
aws s3 cp "$S3/scratch/opensource-arms-@@ARMS_SET@@/" /opt/hapax/arms/ \
  --recursive --region "$REGION"
# `aws s3 cp --recursive` over an empty prefix exits 0, so every input is checked by name
# rather than trusted to the copy's status.
for f in panel_ladder.fa holdout_contigs.fa all.fa shuffled.fa; do
  test -s "/opt/hapax/arms/$f" || { echo "=== missing arm $f ==="; finish "missing arm"; }
done

echo "=== stage 2: micromamba and the pinned geNomad (fatal) ==="
export MAMBA_ROOT_PREFIX=/opt/hapax/mm
mkdir -p "$MAMBA_ROOT_PREFIX"
curl -Ls "@@MICROMAMBA_URL@@" | tar -xj -C /opt/hapax bin/micromamba
/opt/hapax/bin/micromamba create -y -p /opt/hapax/envs/gn -c conda-forge -c bioconda \
  "genomad=@@GENOMAD_VERSION@@" "python=3.11" mmseqs2 diamond hmmer
G="/opt/hapax/bin/micromamba run -p /opt/hapax/envs/gn genomad"
$G --version | tee /opt/hapax/out/genomad_version.txt

echo "=== stage 3: the database (fatal) ==="
mkdir -p /opt/hapax/db && cd /opt/hapax/db
$G download-database .
test -s /opt/hapax/db/genomad_db/version.txt || finish "no database version file"
cp /opt/hapax/db/genomad_db/version.txt /opt/hapax/out/genomad_db_version.txt
# The database is an operating point, so its bytes are recorded the way an index is
# elsewhere in this repo: a hash of the profile index, not just a version string.
sha256sum /opt/hapax/db/genomad_db/genomad_db.index \
  > /opt/hapax/out/genomad_db_index_sha256.txt
cd /opt/hapax

echo "=== stage 4: the arms, cheapest first, each one non-fatal ==="
arm () {   # arm <label> <fasta>
  local label=$1 fa=$2 t0=$SECONDS
  echo "=== arm $label ==="
  if $G end-to-end --cleanup --threads @@THREADS@@ "$fa" "/opt/hapax/out/gn_$label" \
       /opt/hapax/db/genomad_db > "/opt/hapax/log-arm-$label.txt" 2>&1; then
    echo "{\"arm\": \"$label\", \"seconds\": $((SECONDS-t0)), \"status\": \"ok\"}" \
      >> /opt/hapax/out/timings.jsonl
  else
    # Recorded as a refusal rather than left as an absent directory: an empty table and a
    # search that never ran look identical, and this repo has published that confusion.
    echo "{\"arm\": \"$label\", \"seconds\": $((SECONDS-t0)), \"status\": \"failed\"}" \
      >> /opt/hapax/out/timings.jsonl
    cp "/opt/hapax/log-arm-$label.txt" "/opt/hapax/out/failed-$label.txt" || true
  fi
}
set +e
arm panel   /opt/hapax/arms/panel_ladder.fa
arm holdout /opt/hapax/arms/holdout_contigs.fa
arm all     /opt/hapax/arms/all.fa
arm shuf    /opt/hapax/arms/shuffled.fa
set -e

cp /opt/hapax/log-arm-*.txt /opt/hapax/out/ || true
finish "every arm attempted"
