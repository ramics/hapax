#!/usr/bin/env bash
# Every invocation behind results/plasmid_ambiguity/, in order.
#
# WHY THIS FILE EXISTS. The same reason `experiments/plasmid_calls_run.sh` does: which
# output directory holds which arm is the only thing between a run and a census of the
# wrong population. This run has four external evidence channels, two gene callers and six
# geNomad modules, and the staging facts do not fit a README paragraph.
#
# WHAT IT NEEDS STAGED, with what was measured while staging it on 2026-12-06:
#   * micromamba, two environments: DIAMOND 2.1.10 + BLAST+ + seqkit, and geNomad 1.9
#     (bioconda reports 1.9.9) with mmseqs2 and aragorn, python pinned to 3.11.
#   * pyhmmer 0.12.3, pyrodigal-gv 0.3.2 and openpyxl from pypi.
#   * RefSeq viral release 238 (`viral.1.protein.faa.gz`, 722,823 proteins;
#     `viral.1.1.genomic.fna.gz`) and the filtered release catalogues for 222 and 238.
#   * Swiss-Prot `uniprot_sprot.fasta.gz` and Zenodo 4297575 (CC BY 4.0):
#     `non-refseq-genomes.tgz` and `genomes-plasmid.fna.gz`.
#   * Pfam-A.hmm.gz, current release, sha256 recorded in the manifest
#     (277356d1ceeba7ed3fc554bfe0ad58fdd87e52c26c1cf490cc90610dbc098f0e here).
#   * geNomad database 1.7, and `--use-minimal-db`, because the full 227,897-profile
#     marker set does not fit 15 GB. TOOLS.md and [[hapax-opensource-tool-install-facts]].
#   * Pfeifer & Rocha 2024 Supplementary Dataset 1 from static-content.springer.com.
#     academic.oup.com answers 403 from this container, so the 2021 NAR catalogue is not
#     reachable; this 2024 one is larger (1,416 phage-plasmids) and is what is used.
#
# FOUR TRAPS, three of them inherited and one new:
#   1. `public_bench_sets.py --bands ...` DOES NOT reproduce the published arms: the bands
#      list is consumed by the shared RNG. Pass no --bands. (plasmid_calls_run.sh trap 1.)
#   2. The r238 catalogue is 3.4 GB and is streamed; a sets run started before it finished
#      reads a truncated catalogue and writes a complete-looking manifest.
#   3. `genomad marker-classification` and `nn-classification` do NOT accept `--cleanup`,
#      and `aggregated-classification`/`summary` do not accept `-t`. Under `set -e` the
#      chain dies after the modules that do, leaving a directory that looks half-built.
#   4. NEW: `genomad annotate --use-minimal-db` finishes 113 Mbp of plasmid records in four
#      minutes; `nn-classification` on the same input takes twelve. The record-level virus
#      call comes from `summary`, which needs both, so the long pole is the CNN and not the
#      marker search.
set -euo pipefail
S=${STAGE:-/home/user/stage}
HAPAX=${HAPAX:-/home/user/hapax}
cd "$HAPAX"
DIAMOND=$S/mamba/envs/hapaxtools/bin/diamond
GENOMAD=$S/mamba/envs/genomad/bin/genomad

# ---- 1. the arms. Identical to results/public_bench/ and results/plasmid_calls/ -------
python3 -I experiments/public_bench_sets.py \
  --work "$S/work" --out "$S/sets" --seed 1 \
  --index-fasta "$S/refseq/viral.1.protein.faa.gz" \
  --genomic-fasta "$S/refseq/viral.1.1.genomic.fna.gz" \
  --catalog 222="$S/work/viral_r222.tsv" --catalog 238="$S/work/viral_r238.tsv" \
  --nonrefseq-tgz "$S/work/non-refseq-genomes.tgz" \
  --plasmid-fna "$S/work/genomes-plasmid.fna.gz"

# ---- 2. the call sets, searched again from nothing. NOT because the committed ones are
#         doubted: because `--expect` turns the published 995/377/188 into a precondition,
#         and because the fresh manifest is then compared fragment by fragment against the
#         committed one in the result (`fresh_search_comparison`).
python3 -I experiments/comparators.py --sprot-gz "$S/uniprot_sprot.fasta.gz" \
  --out "$S/cmp/sprot_name.fasta" --how name --census "$S/cmp/census_name.json"
"$DIAMOND" makedb --in "$S/cmp/sprot_name.fasta" -d "$S/cmp/sprot_name" --quiet --threads 4
python3 -I experiments/public_bench_tools.py --sets "$S/sets" --out "$S/out_r222" \
  --work "$S/work_protein" --seed 1 --threads 4 --diamond "$DIAMOND" \
  --index r222="$S/sets/index_r222.faa" \
  --protein-only-arm neg_plasmid_b1500 --protein-only-arm neg_plasmid_b1500_shuffled \
  --protein-only-arm nonrefseq_dsDNAphage_b1500 \
  --protein-only-arm nonrefseq_dsDNAphage_b1500_shuffled --skip-published-tools
H=""; for f in "$S"/out_r222/calls_protein_tier_r222_*.tsv; do H="$H --hits $f"; done
python3 -I experiments/witness_subjects.py --viral-faa "$S/refseq/viral.1.protein.faa.gz" \
  $H --out "$S/work_protein/witness_subjects.faa" \
  --census "$S/work_protein/witness_census.json"
FMT=$(python3 -I -c "import sys;sys.path.insert(0,'experiments');import search_hits;
print(' '.join(search_hits.outfmt_args(diamond=True)))")
"$DIAMOND" blastp --db "$S/cmp/sprot_name" \
  --query "$S/work_protein/witness_subjects.faa" \
  --out "$S/work_protein/witness_vs_sprot.tsv" $FMT --evalue 10 --sensitive --quiet \
  --threads 4
python3 -I experiments/plasmid_calls.py --sets "$S/sets" --protein "$S/out_r222" \
  --out "$S/out_plasmid" --work "$S/work_plasmid" --diamond "$DIAMOND" \
  --comparator cellular_name="$S/cmp/sprot_name" \
  --subject-cellular "$S/work_protein/witness_vs_sprot.tsv" \
  --viral-faa "$S/refseq/viral.1.protein.faa.gz" \
  --arm neg_plasmid_b1500 --arm neg_plasmid_b1500_shuffled \
  --arm nonrefseq_dsDNAphage_b1500 --expect neg_plasmid_b1500:995/377/188 \
  --threads 4 --seed 1

# ---- 3. geNomad over the WHOLE records and over the fragments. The whole records are the
#         point: a prophage boundary is a property of the replicon and a 1,500 nt fragment
#         cannot carry one. `--use-minimal-db` exists only on `annotate`, so the six
#         modules are run by hand rather than through `end-to-end`.
for pair in "frag:$S/sets/arms/neg_plasmid_b1500.fna" "records:$S/sets/arms/neg_plasmid.fna"
do
  L=${pair%%:*}; F=${pair#*:}; O=$S/genomad_$L; mkdir -p "$O"
  "$GENOMAD" annotate --use-minimal-db -t 4 --cleanup "$F" "$O" "$S/genomaddb/genomad_db"
  "$GENOMAD" find-proviruses -t 4 --cleanup "$F" "$O" "$S/genomaddb/genomad_db"
  "$GENOMAD" marker-classification -t 4 "$F" "$O" "$S/genomaddb/genomad_db"
  "$GENOMAD" nn-classification "$F" "$O"
  "$GENOMAD" aggregated-classification "$F" "$O"
  "$GENOMAD" summary "$F" "$O"
done

# ---- 4. the gene calls for the controls. One caller for both sides: the phage positive
#         control cannot be compared with a plasmid scan run over NCBI's CDS, because the
#         share would then differ by gene caller as well as by biology.
python3 -I experiments/plasmid_prodigal.py \
  --fasta phage_records="$S/sets/arms/nonrefseq_dsDNAphage.fna" \
  --fasta plasmid_shuffled="$S/sets/arms/neg_plasmid_b1500_shuffled.fna" \
  --fasta plasmid_records="$S/sets/arms/neg_plasmid.fna" --out "$S/prod"

# ---- 5. the evidence. The catalogue, the hallmark selection, the CDS fetch and the scans.
python3 -I experiments/plasmid_evidence.py --out "$S/evid" \
  --pp-xlsx "$S/pp/41467_2024_45757_MOESM4_ESM.xlsx" \
  --pfam-hmm-gz "$S/work/Pfam-A.hmm.gz" --hallmark-hmm "$S/evid/hallmark.hmm" \
  --records plasmid_records="$S/sets/arms/neg_plasmid.fna" \
  --proteins phage_records="$S/prod/phage_records.faa" \
  --proteins plasmid_shuffled="$S/prod/plasmid_shuffled.faa" \
  --threads 4 --seed 1
python3 -I experiments/plasmid_evidence.py --out "$S/evid2" \
  --hallmark-hmm "$S/evid/hallmark.hmm" \
  --proteins plasmid_records_prodigal="$S/prod/plasmid_records.faa" --threads 4 --seed 1

# ---- 6. the tiering, and the re-read of every arm. No search runs here: a tier is a
#         PARTITION of the same 995 fragments, so each tier's rate is arithmetic over the
#         per-fragment call sets results/plasmid_calls/ publishes.
RESULTS=${RESULTS:-$HAPAX/results/plasmid_ambiguity}
mkdir -p "$RESULTS"
python3 -I experiments/plasmid_ambiguity.py \
  --fragments "$S/sets/arms/neg_plasmid_b1500.fna" \
  --records "$S/sets/arms/neg_plasmid.fna" \
  --calls results/plasmid_calls/plasmid_calls_s1.json \
  --fresh-calls "$S/out_plasmid/plasmid_calls_s1.json" \
  --evidence "$S/evid" --genomad-records "$S/genomad_records" \
  --genomad-fragments "$S/genomad_frag" \
  --viral-catalog "$S/work/viral_r238.tsv" \
  --phage-hallmarks "$S/evid/hallmarks_phage_records.json" \
  --shuffled-hallmarks "$S/evid/hallmarks_plasmid_shuffled.json" \
  --plasmid-prodigal-hallmarks "$S/evid2/hallmarks_plasmid_records_prodigal.json" \
  --protein-tier-called "$S/out_r222/calls_protein_tier_r222_neg_plasmid_b1500.txt" \
  --out "$S/out_amb" --seed 1

# ---- 7. the outputs, and the tables generated from them ------------------------------
cp "$S/out_amb/plasmid_ambiguity_s1.json" "$S/out_amb/tiers.tsv" "$RESULTS/"
cp "$S/evid/evidence_s1.json" "$S/evid/hallmark_selection.json" "$RESULTS/"
python3 -I experiments/plasmid_ambiguity_tables.py \
  --result "$RESULTS/plasmid_ambiguity_s1.json" --out "$RESULTS/TABLES.md"
