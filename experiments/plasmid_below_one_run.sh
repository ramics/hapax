#!/usr/bin/env bash
# Every invocation behind results/plasmid_below_one/, in order.
#
# WHY THIS FILE EXISTS. The same reason as experiments/plasmid_calls_run.sh: which output
# directory holds which arm is the only thing between a run and a census of the wrong
# population, and here four tools, two marker sets and five arms are involved. It is also
# where the staging facts live.
#
# WHAT IT NEEDS STAGED, with what was measured while staging it on 2026-12-07:
#   * micromamba 2.10.0. conda-forge, bioconda, pypi, zenodo, osf.io, ictv.global,
#     ftp.ncbi.nlm.nih.gov, ftp.uniprot.org, ftp.ebi.ac.uk and portal.nersc.gov all answer
#     this container.
#   * DIAMOND 2.1.10 (TOOLS.md's pin) with BLAST+ and seqkit, in one env.
#   * geNomad, conda package `genomad=1.9.0 pyhdfd78af_1`, plus mmseqs2 and aragorn, which
#     its package does NOT pull. NOTE: that package's `genomad --version` prints 1.9.9. The
#     pin is the package build, not the string the binary prints, and the two disagree.
#   * geNomad database v1.7 by `genomad download-database`, 2.0 GB.
#   * VirSorter2 2.2.2, which needs the full recipe below and not a bare solve: its
#     vs2.yaml pins scikit-learn=0.22.1, which needs python 3.8, and sklearn 0.22.1 imports
#     np.float, removed in numpy 1.20. A solve of `virsorter=2.2.2 snakemake` on the
#     container's own python ran 20 minutes without converging and was abandoned. Its
#     database is 1.5 GB from https://osf.io/v46sc/download and 9.8 GB extracted.
#   * RefSeq viral release: viral.1.protein.faa.gz and viral.1.1.genomic.fna.gz.
#   * Release catalogues 222 (from the release-catalog/archive/ directory) and 238, streamed
#     and filtered to the viral directory rather than stored whole.
#   * Swiss-Prot uniprot_sprot.fasta.gz, NCBI taxdump.tar.gz, ICTV VMR_MSL41 xlsx.
#   * Zenodo 4297575: non-refseq-genomes.tgz (509 MB) and genomes-plasmid.fna.gz (263 MB).
#
# WHAT IT DOES NOT NEED, and why that is the point. No Pfam release and no hmmsearch: the
# mobile-gene gate's per-fragment removals are read from the committed manifest of PR #90,
# with their file hash in this run's manifest, and the published 30-of-137 and 2-of-238
# columns are asserted before anything new is computed. Three hours and 658 MB for a list
# that is already in the repository is not reproduction, it is re-derivation.
#
# THREE TRAPS, two of them new:
#   1. `public_bench_sets.py --bands ...` does NOT give the published arms. The bands list
#      is consumed by the shared RNG. Pass no --bands. (Inherited from plasmid_calls_run.sh.)
#   2. geNomad's FULL 227,897-profile marker set needs `annotate --splits 8`, and --splits
#      and --use-minimal-db exist only on `annotate`, so either forces the six modules by
#      hand. Guard the later modules with `test -s <stem>_annotate/<stem>_genes.tsv`:
#      mmseqs being OOM-killed does not stop the run, it produces a gene-free result from
#      the neural network alone with no non-zero exit anywhere.
#   3. VirSorter2 writes `max_score = nan` into its own call table - 3 of 115 rows on the
#      plasmid arm and 45 of 232 on the phage arm. Every comparison against a NaN is False,
#      so any ranking built from that column is arbitrary. `plasmid_below_one.py` scores
#      those rows at +inf and counts them; `auroc`, `roc` and `operating_point` all refuse
#      a NaN outright.
set -euxo pipefail
S=${STAGE:-/home/user/stage}
HAPAX=${HAPAX:-/home/user/hapax}
cd "$HAPAX"
DIAMOND=$S/mamba/envs/hapaxtools/bin/diamond
GENOMAD=$S/mamba/envs/genomad/bin/genomad
VIRSORTER=$S/mamba/envs/vs2/bin/virsorter
GDB=$S/db/genomad_db
RESULTS=${RESULTS:-$HAPAX/results/plasmid_below_one}

# ---- 1. the arms. Identical to experiments/plasmid_calls_run.sh stage 1, defaults
#         included, which is what makes 995 / 400 / 365 / 934 reproduce.
python3 -I experiments/public_bench_sets.py \
  --work "$S/work" --out "$S/sets" --seed 1 \
  --index-fasta "$S/refseq/viral.1.protein.faa.gz" \
  --genomic-fasta "$S/refseq/viral.1.1.genomic.fna.gz" \
  --catalog 222="$S/work/viral_r222.tsv" --catalog 238="$S/work/viral_r238.tsv" \
  --nonrefseq-tgz "$S/work/non-refseq-genomes.tgz" \
  --plasmid-fna "$S/work/genomes-plasmid.fna.gz"
python3 -I experiments/public_bench_labels.py --sets "$S/sets" --out "$S/pb" --seed 1 \
  --nodes-dmp "$S/db/nodes.dmp" --names-dmp "$S/db/names.dmp" \
  --vmr-xlsx "$S/work/VMR_MSL41.xlsx"

# ---- 2. the viral side at r222, over the four arms and their shuffled twins -----------
A=""; for a in neg_plasmid_b1500 nonrefseq_dsDNAphage_b1500 nonrefseq_RNA timesplit_whole; do
  A="$A --protein-only-arm $a --protein-only-arm ${a}_shuffled"; done
python3 -I experiments/public_bench_tools.py --sets "$S/sets" --out "$S/out_r222" \
  --work "$S/work_protein" --seed 1 --threads 4 --diamond "$DIAMOND" \
  --index r222="$S/sets/index_r222.faa" $A --skip-published-tools

# ---- 3. the shipped comparator, and the subject side the witness needs ----------------
python3 -I experiments/comparators.py --sprot-gz "$S/uniprot_sprot.fasta.gz" \
  --out "$S/cmp/sprot_name.fasta" --how name --census "$S/cmp/census_name.json"
"$DIAMOND" makedb --in "$S/cmp/sprot_name.fasta" -d "$S/cmp/sprot_name" --quiet --threads 4
FMT=$(python3 -I -c "import sys;sys.path.insert(0,'experiments');import search_hits;
print(' '.join(search_hits.outfmt_args(diamond=True)))")
H=""; for f in "$S"/out_r222/calls_protein_tier_r222_*.tsv; do H="$H --hits $f"; done
python3 -I experiments/witness_subjects.py --viral-faa "$S/refseq/viral.1.protein.faa.gz" \
  $H --out "$S/work_protein/witness_subjects.faa" \
  --census "$S/work_protein/witness_census.json"
"$DIAMOND" blastp --db "$S/cmp/sprot_name" --query "$S/work_protein/witness_subjects.faa" \
  --out "$S/work_protein/witness_vs_sprot.tsv" $FMT --evalue 10 --sensitive --quiet --threads 4

# ---- 4. the published cascade, reproduced before anything new is measured. --expect
#         asserts 995/377/188 before an arm is read; the 137 and the phage arm's
#         400/260/245/238 are read out of its own output and asserted again in stage 7.
python3 -I experiments/plasmid_calls.py --sets "$S/sets" --protein "$S/out_r222" \
  --out "$S/out_plasmid" --work "$S/work_plasmid" --diamond "$DIAMOND" \
  --comparator cellular_name="$S/cmp/sprot_name" \
  --subject-cellular "$S/work_protein/witness_vs_sprot.tsv" \
  --viral-faa "$S/refseq/viral.1.protein.faa.gz" --labels "$S/pb" \
  --arm neg_plasmid_b1500 --arm neg_plasmid_b1500_shuffled \
  --arm nonrefseq_dsDNAphage_b1500 --arm nonrefseq_dsDNAphage_b1500_shuffled \
  --arm nonrefseq_RNA --arm nonrefseq_RNA_shuffled \
  --expect neg_plasmid_b1500:995/377/188 --threads 4 --seed 1
# the whole-genome arm's rival table, which C7 needs. 31.4 Mbp against the name-filtered
# Swiss-Prot; the arm is REQUIRED, not optional, because results/plasmid_calls/ killed the
# dominance rule on it after a fragment-only positive set had withheld it as free.
"$DIAMOND" blastx --db "$S/cmp/sprot_name" --query "$S/sets/arms/timesplit_whole.fna" \
  --out "$S/out_plasmid/rivals_cellular_name_timesplit_whole.tsv" $FMT \
  --evalue 10 --sensitive --quiet --threads 4

# ---- 5. geNomad, as six modules, at BOTH marker sets. The reduced set is the one every
#         published number in this repo for that tool was measured at and is what has to
#         reproduce at 0.6%; the full set is the stronger version of the comparator and is
#         what arm O's oracle reads its per-gene specificity from.
run_genomad(){
  local arm=$1 od=$2; shift 2
  local fa=$S/sets/arms/$arm.fna stem=$arm
  mkdir -p "$od"
  [ -f "$od/${stem}_summary/${stem}_virus_summary.tsv" ] && return
  "$GENOMAD" annotate "$fa" "$od" "$GDB" --splits 8 -t 4 "$@"
  test -s "$od/${stem}_annotate/${stem}_genes.tsv"
  "$GENOMAD" find-proviruses "$fa" "$od" "$GDB" -t 4
  "$GENOMAD" marker-classification "$fa" "$od" "$GDB" -t 4
  "$GENOMAD" nn-classification "$fa" "$od" -t 4
  "$GENOMAD" aggregated-classification "$fa" "$od"   # -t is NOT valid on these two
  "$GENOMAD" summary "$fa" "$od"
}
export PATH=$S/mamba/envs/genomad/bin:$PATH
for arm in neg_plasmid_b1500 nonrefseq_dsDNAphage_b1500 nonrefseq_RNA timesplit_whole \
           neg_plasmid_b1500_shuffled nonrefseq_dsDNAphage_b1500_shuffled; do
  run_genomad "$arm" "$S/gm_full/$arm"
done
for arm in neg_plasmid_b1500 nonrefseq_dsDNAphage_b1500; do
  run_genomad "$arm" "$S/gm_red/$arm" --use-minimal-db
done

# ---- 6. VirSorter2, on the two arms the comparison needs. Its plasmid rate is published
#         and has to reproduce; its recall on the matched positive unit has never been
#         measured by anyone here.
PATH=$S/mamba/envs/vs2/bin:$PATH "$VIRSORTER" config --init-source --db-dir="$S/db/vs2db"
for arm in nonrefseq_dsDNAphage_b1500 neg_plasmid_b1500; do
  [ -f "$S/vs2_$arm/final-viral-score.tsv" ] && continue
  PATH=$S/mamba/envs/vs2/bin:$PATH "$VIRSORTER" run -w "$S/vs2_$arm" \
    -i "$S/sets/arms/$arm.fna" --min-length 1500 --min-score 0.5 -j 4 \
    --include-groups dsDNAphage,ssDNA,RNA,NCLDV,lavidaviridae --use-conda-off all
done

# ---- 7. the arms of this run. The two --expect columns stop it before anything new is
#         computed if the cascade does not reproduce fragment by fragment.
python3 -I experiments/plasmid_below_one.py \
  --sets "$S/sets" --protein "$S/out_r222" --rivals "$S/out_plasmid" \
  --subject-cellular "$S/work_protein/witness_vs_sprot.tsv" \
  --viral-faa "$S/refseq/viral.1.protein.faa.gz" \
  --gate results/mobile_gene_gate/mobile_gene_gate_plasmid_s1.json \
  --tiers results/plasmid_ambiguity/tiers.tsv \
  --divergence-grid results/rna_margin/rule.json \
  --arm neg_plasmid_b1500 --arm nonrefseq_dsDNAphage_b1500 --arm nonrefseq_RNA \
  --arm timesplit_whole \
  --arm neg_plasmid_b1500_shuffled --arm nonrefseq_dsDNAphage_b1500_shuffled \
  --arm nonrefseq_RNA_shuffled \
  --expect neg_plasmid_b1500_shuffled:0/0/0/0 \
  --expect nonrefseq_dsDNAphage_b1500_shuffled:0/0/0/0 \
  --expect nonrefseq_RNA_shuffled:0/0/0/0 \
  --expect neg_plasmid_b1500:377/188/137/107 \
  --expect nonrefseq_dsDNAphage_b1500:260/245/238/236 \
  --genomad neg_plasmid_b1500="$S/gm_full/neg_plasmid_b1500" \
  --genomad nonrefseq_dsDNAphage_b1500="$S/gm_full/nonrefseq_dsDNAphage_b1500" \
  --genomad nonrefseq_RNA="$S/gm_full/nonrefseq_RNA" \
  --genomad timesplit_whole="$S/gm_full/timesplit_whole" \
  --genomad neg_plasmid_b1500_shuffled="$S/gm_full/neg_plasmid_b1500_shuffled" \
  --genomad nonrefseq_dsDNAphage_b1500_shuffled="$S/gm_full/nonrefseq_dsDNAphage_b1500_shuffled" \
  --genomad-reduced neg_plasmid_b1500="$S/gm_red/neg_plasmid_b1500" \
  --genomad-reduced nonrefseq_dsDNAphage_b1500="$S/gm_red/nonrefseq_dsDNAphage_b1500" \
  --virsorter neg_plasmid_b1500="$S/vs2_neg_plasmid_b1500" \
  --virsorter nonrefseq_dsDNAphage_b1500="$S/vs2_nonrefseq_dsDNAphage_b1500" \
  --genomad-marker-metadata "$GDB/genomad_marker_metadata.tsv" \
  --out "$S/out_below" --seed 1

# ---- 8. the tables, generated into the repository from the manifest -------------------
mkdir -p "$RESULTS"
cp "$S/out_below/plasmid_below_one_s1.json" "$RESULTS/plasmid_below_one_s1.json"
python3 -I experiments/plasmid_below_one_tables.py \
  --result "$RESULTS/plasmid_below_one_s1.json" --out "$RESULTS/TABLES.md"
