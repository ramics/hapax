#!/usr/bin/env bash
# Every invocation behind results/plasmid_calls/, in order.
#
# WHY THIS FILE EXISTS. Same reason as `experiments/public_bench_run.sh`: which output
# directory holds which arm is the only thing standing between a run and a census of the
# wrong population, and this run has six arms over six query sets and five comparator
# indexes. It is also where the staging facts live, because the plasmid comparator is 3.2 GB
# of GenBank that no README paragraph can carry.
#
# WHAT IT NEEDS STAGED, with what was measured while staging it on 2026-12-05:
#   * micromamba 2.0.5, one environment, DIAMOND 2.1.10 (TOOLS.md's pin) + BLAST+ + seqkit.
#   * RefSeq viral release 238: `viral.1.protein.faa.gz` (722,823 proteins) and
#     `viral.1.1.genomic.fna.gz`, plus the release catalogues for 222 and 238 (streamed and
#     filtered to the viral directory, never stored whole).
#   * Swiss-Prot `uniprot_sprot.fasta.gz` (576,073 entries) and NCBI `taxdump.tar.gz`.
#   * ICTV VMR `VMR_MSL41.v1.20260729.xlsx` (CC BY 4.0) for the RNA/DNA labels.
#   * Zenodo 4297575 (CC BY 4.0): `genomes-plasmid.fna.gz` and `non-refseq-genomes.tgz`.
#   * The 11-part RefSeq plasmid release, `plasmid.N.genomic.gbff.gz`, 3.2 GB gzipped.
#     `plasmid.*.protein.faa.gz` exists for 2 of the 11 parts and holds 140 KB, which is why
#     the proteins are parsed out of the GenBank files instead.
#
# THREE STAGING TRAPS, all of which cost a re-run here:
#   1. `public_bench_sets.py --bands 1500 3000` DOES NOT give the published arms. The bands
#      list is consumed by the shared RNG, so restricting it advances the stream differently
#      and the plasmid arm draws 997 fragments instead of 995. Pass no --bands.
#   2. The two release catalogues are streamed in parallel and the r238 one is 3.4 GB. A
#      `public_bench_sets.py` started before it finished read a truncated catalogue, found
#      34 query genomes instead of 934, and wrote a complete-looking manifest.
#   3. `plasmid_calls.py --expect` exists because of 1 and 2. It asserts the published
#      995/377/188 before any arm is read and stops if they do not reproduce.
set -euo pipefail
S=${STAGE:-/home/user/stage}
HAPAX=${HAPAX:-/home/user/hapax}
cd "$HAPAX"
DIAMOND=$S/mamba/envs/hapaxtools/bin/diamond

# ---- 1. the arms. Identical to results/public_bench/, defaults included ---------------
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

# ---- 2. the viral side, at r222. The same invocation public_bench_run.sh stage 3 makes,
#         over the five arms this experiment needs and their shuffled twins.
A=""; for a in neg_plasmid_b1500 timesplit_whole timesplit_b1500 nonrefseq_RNA \
               nonrefseq_dsDNAphage_b1500; do
  A="$A --protein-only-arm $a --protein-only-arm ${a}_shuffled"; done
python3 -I experiments/public_bench_tools.py --sets "$S/sets" --out "$S/out_r222" \
  --work "$S/work_protein" --seed 1 --threads 4 --diamond "$DIAMOND" \
  --index r222="$S/sets/index_r222.faa" $A --skip-published-tools

# ---- 3. the comparators. Two filters of ONE Swiss-Prot release plus the release as
#         shipped, which is arm B's control that can fail.
python3 -I experiments/comparators.py --sprot-gz "$S/uniprot_sprot.fasta.gz" \
  --out "$S/cmp/sprot_name.fasta" --how name --census "$S/cmp/census_name.json"
python3 -I experiments/comparators.py --sprot-gz "$S/uniprot_sprot.fasta.gz" \
  --out "$S/cmp/sprot_tax.fasta" --how taxonomy --nodes-dmp "$S/db/nodes.dmp" \
  --census "$S/cmp/census_tax.json"
zcat "$S/uniprot_sprot.fasta.gz" > "$S/cmp/sprot_as_shipped.fasta"
for n in name tax as_shipped; do
  "$DIAMOND" makedb --in "$S/cmp/sprot_$n.fasta" -d "$S/cmp/sprot_$n" --quiet --threads 4
done

# ---- 4. the plasmid comparator, and its holdout. THREE passes over the same 3.2 GB:
#         everything, then the sampled negatives' own records, then everything minus those
#         records' protein SEQUENCES. By sequence and not by accession: exact deduplication
#         means the identical protein can have been written under whichever record reached
#         it first, so an accession holdout leaves the negative's own gene in the index.
GB=""; for i in $(seq 1 11); do GB="$GB --gbff $S/plasmiddb/plasmid.$i.genomic.gbff.gz"; done
python3 -I experiments/plasmid_proteins.py $GB \
  --out "$S/plasmiddb/plasmid_proteins.faa" --census "$S/plasmiddb/census.json"
grep '>' "$S/sets/arms/neg_plasmid.fna" | sed 's/^>//' | cut -d'|' -f1 | sort -u \
  > "$S/plasmiddb/sampled_accessions.txt"
python3 -I experiments/plasmid_proteins.py $GB \
  --only-records "$S/plasmiddb/sampled_accessions.txt" \
  --out "$S/plasmiddb/sampled_proteins.faa" --census "$S/plasmiddb/census_sampled.json"
python3 -I experiments/plasmid_proteins.py $GB \
  --exclude-fasta "$S/plasmiddb/sampled_proteins.faa" \
  --out "$S/plasmiddb/plasmid_heldout.faa" --census "$S/plasmiddb/census_heldout.json"
for n in proteins heldout; do
  tgt=plasmid_full; [ "$n" = heldout ] && tgt=plasmid_heldout
  "$DIAMOND" makedb --in "$S/plasmiddb/plasmid_$n.faa" -d "$S/plasmiddb/$tgt" \
    --quiet --threads 4
done

# ---- 5. the subject side, for the witness arms. One blastp of the implicated viral
#         subjects against each witness index; `witness_subjects.py` raises rather than
#         writing an empty query file, because an empty FASTA searches cleanly and reads as
#         "this arm removed nothing".
H=""; for f in "$S"/out_r222/calls_protein_tier_r222_*.tsv; do H="$H --hits $f"; done
python3 -I experiments/witness_subjects.py --viral-faa "$S/refseq/viral.1.protein.faa.gz" \
  $H --out "$S/work_protein/witness_subjects.faa" \
  --census "$S/work_protein/witness_census.json"
FMT=$(python3 -I -c "import sys;sys.path.insert(0,'experiments');import search_hits;
print(' '.join(search_hits.outfmt_args(diamond=True)))")
for db in "$S/cmp/sprot_name:witness_vs_sprot" "$S/plasmiddb/plasmid_full:witness_vs_plasmid"
do
  "$DIAMOND" blastp --db "${db%%:*}" --query "$S/work_protein/witness_subjects.faa" \
    --out "$S/work_protein/${db##*:}.tsv" $FMT --evalue 10 --sensitive --quiet --threads 4
done

# ---- 6. the arms. One invocation over the fragment arms, because the manifest is per
#         invocation and a second pass into the same --out would replace the first's results
#         - the defect public_bench_run.sh records as costing it 40 of 88 rows.
python3 -I experiments/plasmid_calls.py --sets "$S/sets" --protein "$S/out_r222" \
  --out "$S/out_plasmid" --work "$S/work_plasmid" --diamond "$DIAMOND" \
  --comparator cellular_name="$S/cmp/sprot_name" \
  --comparator cellular_taxonomy="$S/cmp/sprot_tax" \
  --comparator cellular_as_shipped="$S/cmp/sprot_as_shipped" \
  --comparator plasmid_full="$S/plasmiddb/plasmid_full" \
  --comparator plasmid_heldout="$S/plasmiddb/plasmid_heldout" \
  --subject-cellular "$S/work_protein/witness_vs_sprot.tsv" \
  --subject-plasmid "$S/work_protein/witness_vs_plasmid.tsv" \
  --viral-faa "$S/refseq/viral.1.protein.faa.gz" --labels "$S/pb" \
  --conjunction witness_fallback,E_subject_plasmid_witness_fallback \
  --conjunction witness_fallback,F_plasmid_gene_in_a_viral_record_fallback \
  --conjunction witness_fallback,A_plasmid_competitor_plasmid_heldout \
  --arm neg_plasmid_b1500 --arm neg_plasmid_b1500_shuffled \
  --arm nonrefseq_RNA --arm nonrefseq_RNA_shuffled \
  --arm nonrefseq_dsDNAphage_b1500 --arm nonrefseq_dsDNAphage_b1500_shuffled \
  --arm timesplit_b1500 --arm timesplit_b1500_shuffled \
  --expect neg_plasmid_b1500:995/377/188 --threads 4 --seed 1

# ---- 7. the whole-genome arm, with the cellular comparator only. Arm A's query-side
#         comparators are NOT searched here and that is a scheduling decision, recorded as
#         one: the arm is already dead on the fragment arms, and 31.4 Mbp against 3.8M
#         proteins is about an hour per comparator. Arms E and F need no query-side search.
"$DIAMOND" blastx --db "$S/cmp/sprot_name" --query "$S/sets/arms/timesplit_whole.fna" \
  --out "$S/out_plasmid_whole/rivals_cellular_name_timesplit_whole.tsv" $FMT \
  --evalue 10 --sensitive --quiet --threads 4
python3 -I experiments/plasmid_calls.py --sets "$S/sets" --protein "$S/out_r222" \
  --out "$S/out_plasmid_whole" --work "$S/work_plasmid" --diamond "$DIAMOND" \
  --comparator cellular_name="$S/cmp/sprot_name" \
  --subject-cellular "$S/work_protein/witness_vs_sprot.tsv" \
  --subject-plasmid "$S/work_protein/witness_vs_plasmid.tsv" \
  --viral-faa "$S/refseq/viral.1.protein.faa.gz" --labels "$S/pb" \
  --conjunction witness_fallback,F_plasmid_gene_in_a_viral_record_fallback \
  --arm timesplit_whole --threads 4 --seed 1

# ---- 8. the real assembly, from the contigs this repo commits. The protein tier is
#         re-searched at the CURRENT release (r238), which is what the production run used,
#         and the arm's own name is `library_contigs`. This is NOT the shipped cascade: the
#         cascade removes nucleotide-identifiable sequence in earlier tiers, so the call set
#         here is its own population, and it reproduces the library's 1,133 and 742 anyway.
mkdir -p "$S/sets2/arms" "$S/out_prod" "$S/out_plasmid_prod"
zcat results/prod_SRR34217566/sample_contigs.fa.gz > "$S/sets2/arms/library_contigs.fna"
"$DIAMOND" makedb --in "$S/refseq/viral.1.protein.faa.gz" -d "$S/refseq/viral_r238" \
  --quiet --threads 4
"$DIAMOND" blastx --db "$S/refseq/viral_r238" --query "$S/sets2/arms/library_contigs.fna" \
  --out "$S/out_prod/calls_protein_tier_r238_library_contigs.tsv" $FMT \
  --evalue 10 --sensitive --quiet --threads 4
python3 -I experiments/witness_subjects.py --viral-faa "$S/refseq/viral.1.protein.faa.gz" \
  --hits "$S/out_prod/calls_protein_tier_r238_library_contigs.tsv" \
  --out "$S/out_prod/witness_subjects.faa" --census "$S/out_prod/witness_census.json"
for db in "$S/cmp/sprot_name:witness_vs_sprot" "$S/plasmiddb/plasmid_full:witness_vs_plasmid"
do
  "$DIAMOND" blastp --db "${db%%:*}" --query "$S/out_prod/witness_subjects.faa" \
    --out "$S/out_prod/${db##*:}.tsv" $FMT --evalue 10 --sensitive --quiet --threads 4
done
python3 -I experiments/plasmid_calls.py --sets "$S/sets2" --protein "$S/out_prod" \
  --index r238 --out "$S/out_plasmid_prod" --work "$S/work_plasmid_prod" \
  --diamond "$DIAMOND" --comparator cellular_name="$S/cmp/sprot_name" \
  --subject-cellular "$S/out_prod/witness_vs_sprot.tsv" \
  --subject-plasmid "$S/out_prod/witness_vs_plasmid.tsv" \
  --viral-faa "$S/refseq/viral.1.protein.faa.gz" \
  --conjunction witness_fallback,F_plasmid_gene_in_a_viral_record_fallback \
  --arm library_contigs --threads 4 --seed 1

# ---- 9. the tables, generated into the repository from the three manifests -------------
RESULTS=${RESULTS:-$HAPAX/results/plasmid_calls}
mkdir -p "$RESULTS"
cp "$S/out_plasmid/plasmid_calls_s1.json" "$RESULTS/plasmid_calls_s1.json"
cp "$S/out_plasmid_whole/plasmid_calls_s1.json" "$RESULTS/plasmid_calls_whole_s1.json"
cp "$S/out_plasmid_prod/plasmid_calls_s1.json" "$RESULTS/plasmid_calls_library_s1.json"
cp "$S/cmp/census_name.json" "$S/cmp/census_tax.json" "$RESULTS/"
cp "$S/plasmiddb/census.json" "$RESULTS/plasmid_proteins_census.json"
cp "$S/plasmiddb/census_heldout.json" "$RESULTS/plasmid_proteins_heldout_census.json"
cp "$S/plasmiddb/census_sampled.json" "$RESULTS/plasmid_proteins_sampled_census.json"
python3 -I experiments/plasmid_calls_tables.py \
  --result "$RESULTS/plasmid_calls_s1.json" \
  --result "$RESULTS/plasmid_calls_whole_s1.json" \
  --result "$RESULTS/plasmid_calls_library_s1.json" \
  --out "$RESULTS/TABLES.md"
