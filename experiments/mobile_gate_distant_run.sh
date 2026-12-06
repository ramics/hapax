#!/usr/bin/env bash
# Every invocation behind results/mobile_gate_distant/, in order. Read
# experiments/mobile_gate_distant.json first.
#
# WHAT IT NEEDS STAGED, with what was measured while staging it on 2026-12-06:
#   * micromamba, one environment: DIAMOND 2.1.10 (TOOLS.md's pin) + BLAST+ 2.17.0 + seqkit.
#   * pyhmmer and pyrodigal-gv from pypi at requirements.txt's pins; `pip install -e .`,
#     without which nine test modules fail to collect.
#   * RefSeq viral release 238: viral.1.protein.faa.gz, viral.1.genomic.gbff.gz. The gbff's
#     sha256 is c2a2f2cb... and the fna's 7db0872d..., BYTE-IDENTICAL to the release
#     experiments/distant_panel.json was selected from, so the panel rebuilds from the
#     release rather than from efetch and the axis is the committed one.
#   * Swiss-Prot uniprot_sprot.fasta.gz, for the cellular rival and the subject witness.
#   * Pfam-A.hmm.gz, sha256 277356d1ceeba7ed3fc554bfe0ad58fdd87e52c26c1cf490cc90610dbc098f0e
#     - the same release results/plasmid_ambiguity/ and results/mobile_gene_gate/ hashed, so
#     K5 of the declaration is clear and the instrument is the same instrument.
#   * No SRA, no Berlin assembly, no geNomad/VirSorter2/Jaeger. The specificity arm of
#     results/distant_range/ is NOT re-run here and no number from it is claimed; the
#     declaration says so in `what_is_in_scope_and_what_is_not`.
#
# THE ONE FLAG THAT IS NOT THE PRODUCTION DEFAULT, AND WHY. Every viral search below runs
# `--max-target-seqs 0`. The production protein tier does not, and DIAMOND's default top-25
# would make the tier removal INVALID as a hit filter: a removed subject would take its slot
# with it instead of letting the 26th row through, so a tier would remove more than it says,
# silently, in the direction of less retention. `distant_range verify` exists to prove the
# filter equals a real rebuild and that proof only holds at 0.
set -euo pipefail
S=${STAGE:-/home/user/stage}
WK=${WK:-/home/user/wk/mgd}
HAPAX=${HAPAX:-/home/user/hapax}
THREADS=${THREADS:-4}
cd "$HAPAX"
D=$S/mamba/envs/hapaxtools/bin/diamond
FMT=$(python3 -I -c "import sys;sys.path.insert(0,'experiments');import search_hits;
print(' '.join(search_hits.outfmt_args(diamond=True)))")
mkdir -p "$WK/hits"

step () { echo "=== $(date -Is) $*"; }

# ---- 1. the arms: the committed panel, its 1,500 nt fragments, five shuffled nulls -----
if [ ! -s "$WK/panel/members.json" ]; then
  step "panel"
  python3 -I experiments/mobile_gate_distant.py panel \
    --gbff "$S/refseq/viral.1.genomic.gbff.gz" --out "$WK/panel" --seed 1
fi

# ---- 2. the two indexes ----------------------------------------------------------------
if [ ! -s "$WK/viral_r238.dmnd" ]; then
  step "makedb viral"
  "$D" makedb --in "$S/refseq/viral.1.protein.faa.gz" -d "$WK/viral_r238" \
    --quiet --threads "$THREADS"
fi
if [ ! -s "$WK/sprot_name.dmnd" ]; then
  step "the cellular comparator, by name, from the shared module"
  python3 -I experiments/comparators.py --sprot-gz "$S/uniprot_sprot.fasta.gz" \
    --out "$WK/sprot_name.fasta" --how name --census "$WK/census_name.json"
  "$D" makedb --in "$WK/sprot_name.fasta" -d "$WK/sprot_name" --quiet --threads "$THREADS"
fi

# ---- 3. the searches. One per arm per index; the tiers are a FILTER over these. ---------
blastx_arm () {  # blastx_arm <arm> <query.fna>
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
for s in 1 2 3 4 5; do blastx_arm "shuffled_s$s" "$WK/panel/shuffled_s$s.fna"; done

# The blastp of the panel's own CDS translations. This is the AXIS and half the removal:
# the tier is the union of what this route and the blastx route reach, because they do not
# see the same index - 2,738 subjects only the blastx sees, and taking one route's removal
# is the bug that made results/distant_range/'s deepest tier read 45% called.
if [ ! -s "$WK/hits/panel_cds_blastp.tsv" ]; then
  step "blastp panel CDS vs viral"
  "$D" blastp --db "$WK/viral_r238" --query "$WK/panel/panel_cds.faa" \
    --out "$WK/hits/panel_cds_blastp.tsv" $FMT --evalue 10 --sensitive \
    --max-target-seqs 0 --quiet --threads "$THREADS"
fi

# ---- 4. the subject witness's own search, over every subject any arm implicates ---------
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

# ---- 5. the instrument: the family set and the two profile libraries -------------------
# ONE LIBRARY PER CLASS, not per declared breadth. The breadths are nested filters on the
# family names in sets.json; a library-per-breadth run silently searched a stale pre-audit
# library left in the stage directory (results/mobile_gene_gate/ trap 4).
if [ ! -s "$S/mgg/family_set.json" ]; then
  step "select the families"
  python3 -I experiments/mobile_gene_gate.py --stage select \
    --pfam-hmm-gz "$S/pfam/Pfam-A.hmm.gz" --hmm-dir "$S/hmm" --out "$S/mgg"
fi

# ---- 6. the scan over the implicated subjects ------------------------------------------
if [ ! -s "$WK/scans/scans.json" ]; then
  step "scan the witness subjects"
  python3 -I experiments/mobile_gene_gate.py --stage scan \
    --hmm-dir "$S/hmm" --faa "subjects=$WK/witness_subjects.faa" \
    --out "$WK/scans" --threads "$THREADS" --seed 1
fi

# ---- 7. the gate, per tier, per arm ----------------------------------------------------
step "the gate"
V=""; C=""
for arm in panel_genomes panel_fragments shuffled_s1 shuffled_s2 shuffled_s3 \
           shuffled_s4 shuffled_s5; do
  V="$V --viral-hits $arm=$WK/hits/viral_$arm.tsv"
  C="$C --cellular-hits $arm=$WK/hits/cell_$arm.tsv"
done
python3 -I experiments/mobile_gate_distant.py gate \
  --panel "$WK/panel" --panel-hits "$WK/hits/panel_cds_blastp.tsv" \
  --genome-hits "$WK/hits/viral_panel_genomes.tsv" $V $C \
  --subject-cellular "$WK/witness_vs_sprot.tsv" \
  --hmm-dir "$S/hmm" --scans "$WK/scans/scans.json" \
  --out "$WK/out" --seed 1

# ---- 8. K4: the filter must equal a real index rebuild, and the baseline must reproduce --
# Both halves, computed here and PASSED IN to the report, so the verdict cannot be written
# against a staging that did not reproduce. `verify` exits non-zero on disagreement.
if [ ! -s "$WK/out/verify_id25.json" ]; then
  step "verify: the hit filter against a real id25 rebuild"
  zcat "$S/refseq/viral.1.protein.faa.gz" > "$WK/viral_r238.faa"
  python3 -I experiments/distant_range.py verify --work "$WK/verify" \
    --index-faa "$WK/viral_r238.faa" --panel-cds-aa "$WK/panel/panel_cds.faa" \
    --panel-hits "$WK/hits/panel_cds_blastp.tsv" \
    --genome-hits "$WK/hits/viral_panel_genomes.tsv" \
    --genomes-fa "$WK/panel/panel_genomes.fna" --tier id25 \
    --diamond "$D" --threads "$THREADS" --out "$WK/out" --seed 1
fi
AGREES=$(python3 -I -c "import json;print(json.load(open('$WK/out/verify_id25.json'))['agree'])")
BASE=$(python3 -I -c "
import json
c=json.load(open('results/distant_range/cascade.json'))
g=json.load(open('$WK/out/gate.json'))
rows=[]
for t in ('none','self','id50','id35','id25'):
    a=c[t]['arms']['panel']['after_region_contest']; m=g['tiers'][t]['panel_genomes']
    rows.append('%s committed %d/%d, here %d/%d' % (t, a['called_before'], a['called_after'],
                                                    m['protein_tier'], m['contest_survivors']))
print('; '.join(rows))")
echo "K4 baseline: $BASE"
echo "K4 verify agrees: $AGREES"
[ "$AGREES" = "True" ] || { echo "FATAL: the hit filter and the rebuilt index disagree" >&2; exit 1; }

step "the report"
python3 -I experiments/mobile_gate_distant.py report \
  --panel "$WK/panel" --gate "$WK/out" --out "$WK/out" --seed 1 --draws 200 \
  --pfam-sha256-matches --verify-agrees --baseline-check "$BASE"

step "ALL PASSES FINISHED"
