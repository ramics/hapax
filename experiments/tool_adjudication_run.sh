#!/usr/bin/env bash
# Every invocation behind results/tool_adjudication/, in order.
#
# WHY THIS FILE EXISTS. The same reason `experiments/viral_calls_run.sh` does: which
# directory is which arm is the only thing standing between a run and a census of the
# wrong one, and three of the arms here are new. It also records the one thing this
# experiment needed that no other result directory supplies - the shipped viral call set
# as a contig list - and how it was re-derived rather than read.
#
# WHAT IT NEEDS STAGED, all of it free and all of it fetched by step 0:
#   * DIAMOND 2.1.10, TOOLS.md's pin.
#   * RefSeq `viral.1.protein.faa.gz`. On 2026-12-05 this was 722,823 proteins, the count
#     every other results/ directory records, so the operating point is the same one. A
#     different count is a different index and must be reported as one rather than as a
#     reproduction.
#   * UniProt `uniprot_sprot.fasta.gz`, 576,073 entries, and `sprot_nonviral` built from
#     it by the same name filter `viral_calls_run.sh` uses - 557,962 kept, 18,111 dropped.
#   * Pfam-A.hmm, 53,275 models, for the C2 channel. `ftp.ebi.ac.uk` dropped the transfer
#     at 250 MB of 658 MB on the first attempt and finished on a `curl -C -` resume; the
#     loop below is why, and `gzip -t` is what caught it
#     (an incomplete .gz that pyhmmer would have read as a shorter atlas).
#   * NCBI `taxdump.tar.gz`, nodes.dmp only, for the taxonomy channel's lineage walk.
#
# WHAT IT DOES NOT NEED. None of geNomad, VirSorter2 or Jaeger is re-run: their call lists
# and their per-band scored censuses are committed under results/opensource_bench/, and
# re-running them at some other operating point would make the comparison a different
# experiment. The one thing their committed output does NOT carry is which contigs
# VirSorter2 scored, and SPEC 12.17 records that as open rather than inferring it.
#
# ONE TRAP, AND IT IS A PROVENANCE TRAP. Once these result files are tracked, running this
# script with OUT inside the repo dirties the tree WHILE the run is in flight, so every
# manifest it writes records `tree_dirty: true` - the thing CLAUDE.md calls unresolved
# provenance. Point OUT at a work directory and copy the files in afterwards. The
# committed run was made from a clean tree for that reason, and re-running this script
# end to end afterwards reproduced every number in it with only the manifests' own fields
# differing.
set -euo pipefail
S=${STAGE:-/home/user/stage}
W=${WORK:-/home/user/wk}
HAPAX=${HAPAX:-/home/user/hapax}
OUT=${OUT:-$HAPAX/results/tool_adjudication}
cd "$HAPAX"
mkdir -p "$S" "$W"
OF="--outfmt 6 qseqid sseqid pident length mismatch gapopen qstart qend sstart send evalue bitscore qlen slen"

# ---- 0. staging.
if [ ! -x "$S/diamond" ]; then
  curl -sL -o "$S/diamond.tar.gz" \
    https://github.com/bbuchfink/diamond/releases/download/v2.1.10/diamond-linux64.tar.gz
  tar xzf "$S/diamond.tar.gz" -C "$S"
fi
[ -f "$S/viral.1.protein.faa.gz" ] || curl -s -o "$S/viral.1.protein.faa.gz" \
  https://ftp.ncbi.nlm.nih.gov/refseq/release/viral/viral.1.protein.faa.gz
[ -f "$S/uniprot_sprot.fasta.gz" ] || curl -s -o "$S/uniprot_sprot.fasta.gz" \
  https://ftp.uniprot.org/pub/databases/uniprot/current_release/knowledgebase/complete/uniprot_sprot.fasta.gz
[ -f "$S/nodes.dmp" ] || { curl -s -o "$S/taxdump.tar.gz" \
  https://ftp.ncbi.nlm.nih.gov/pub/taxonomy/taxdump.tar.gz
  tar xzf "$S/taxdump.tar.gz" -C "$S" nodes.dmp; }
# The resume loop, and the integrity check that makes a truncated atlas loud.
for _ in 1 2 3 4 5 6; do
  gzip -t "$S/Pfam-A.hmm.gz" 2>/dev/null && break
  curl -sS -C - --retry 5 --retry-all-errors -o "$S/Pfam-A.hmm.gz" \
    https://ftp.ebi.ac.uk/pub/databases/Pfam/current_release/Pfam-A.hmm.gz || true
done
gzip -t "$S/Pfam-A.hmm.gz"
[ -f "$S/Pfam-A.hmm" ] || gunzip -c "$S/Pfam-A.hmm.gz" > "$S/Pfam-A.hmm"

# The cellular comparator, by the SAME name filter viral_calls_run.sh applies. Copied
# rather than imported because it is four words and a stream, and the count it must
# produce (557,962 kept, 18,111 dropped) is asserted below rather than trusted.
python3 -I - <<'PYEOF'
import gzip
names = ("virus", "phage", "viridae", "viroid")
keep = drop = 0
with gzip.open("/home/user/stage/uniprot_sprot.fasta.gz", "rt") as f, \
     open("/home/user/stage/sprot_nonviral.fasta", "w") as o:
    w = False
    for line in f:
        if line.startswith(">"):
            w = not any(n in line.lower() for n in names)
            keep += w; drop += not w
        if w:
            o.write(line)
print(f"sprot_nonviral: kept {keep} dropped {drop}")
assert (keep, drop) == (557962, 18111), "the cellular comparator is not the pinned one"
PYEOF
"$S/diamond" makedb --in "$S/viral.1.protein.faa.gz" -d "$S/viral" --quiet
"$S/diamond" makedb --in "$S/sprot_nonviral.fasta" -d "$S/sprot_nonviral" --quiet

# ---- 1. the arms, from the same builder and the same seed as results/opensource_bench/,
#         so the member lists and the shuffled twin are that benchmark's own.
python3 -I experiments/opensource_bench.py --out "$W/arms" --seed 1
zcat results/prod_SRR34217566/sample_contigs.fa.gz > "$W/contigs.fa"

# ---- 2. the two searches, real and null. ~100 s each on four threads.
#         --max-target-seqs 25 because the region contest is a comparison BETWEEN
#         alignments over a region and a one-target search cannot form one.
for db in viral sprot_nonviral; do
  "$S/diamond" blastx --db "$S/$db" --query "$W/contigs.fa" \
    --out "$W/h_${db}_contigs.tsv" --threads 4 $OF \
    --max-target-seqs 25 --evalue 10 --sensitive --quiet
  "$S/diamond" blastx --db "$S/$db" --query "$W/arms/shuffled.fa" \
    --out "$W/h_${db}_shuffled.tsv" --threads 4 $OF \
    --max-target-seqs 25 --evalue 10 --sensitive --quiet
  "$S/diamond" blastx --db "$S/$db" --query results/holdout_cascade/holdout_contigs.fa \
    --out "$W/h_holdout_$db.tsv" --threads 4 $OF \
    --max-target-seqs 25 --evalue 10 --sensitive --quiet
done

# ---- 3. the witness arm's search. The subjects are the ones the CONTEST's survivors
#         name, extracted from the index's own FASTA so the sequence the witness reasons
#         about is the sequence the call named.
python3 -I experiments/tool_adjudication.py --phase subjects --out "$W/adj" \
  --members "$W/arms" --viral-hits "$W/h_viral_contigs.tsv" \
  --cellular-hits "$W/h_sprot_nonviral_contigs.tsv" --seed 1
python3 -I - <<'PYEOF'
import gzip
want = {l.strip() for l in open("/home/user/wk/adj/subjects.txt") if l.strip()}
keep, n = False, 0
with open("/home/user/wk/subjects.faa", "w") as out:
    for line in gzip.open("/home/user/stage/viral.1.protein.faa.gz", "rt"):
        if line.startswith(">"):
            keep = line[1:].split()[0] in want
            n += keep
        if keep:
            out.write(line)
assert n == len(want), f"{len(want) - n} subjects are not in the index FASTA"
print(f"witness subjects: {n}")
PYEOF
"$S/diamond" blastp --db "$S/sprot_nonviral" --query "$W/subjects.faa" \
  --out "$W/h_subject_cellular.tsv" --threads 4 $OF \
  --max-target-seqs 25 --evalue 10 --sensitive --quiet

# ---- 4. THE KILL SWITCH FIRST. results/holdout_cascade/ withheld a published genome by
#         deposit date, and both gates were declared with "if this genome is not kept the
#         rule is wrong whatever the background arms say". The same holds of a
#         re-derivation: this phase raises if the call is lost, so a broken path stops here
#         rather than producing a plausible table.
python3 -I experiments/tool_adjudication.py --phase holdout --out "$OUT" \
  --viral-hits "$W/h_holdout_viral.tsv" \
  --cellular-hits "$W/h_holdout_sprot_nonviral.tsv" \
  --members "$W/arms" --contigs results/holdout_cascade/holdout_contigs.fa --seed 1

# ---- 5. the four arms. `library` is the measurement; the other three are the controls,
#         and two of them MUST be non-zero (a control that cannot fire cannot fail).
COMMON=(--members "$W/arms" --viral-hits "$W/h_viral_contigs.tsv"
        --cellular-hits "$W/h_sprot_nonviral_contigs.tsv"
        --subject-cellular-hits "$W/h_subject_cellular.tsv"
        --viral-faa "$S/viral.1.protein.faa.gz" --seed 1)
python3 -I experiments/tool_adjudication.py --phase adjudicate --out "$OUT" \
  "${COMMON[@]}" --nodes-dmp "$S/nodes.dmp" --arm library
for arm in background_taxonomic background_rrna; do
  python3 -I experiments/tool_adjudication.py --phase adjudicate --out "$OUT" \
    "${COMMON[@]}" --arm "$arm"
done
python3 -I experiments/tool_adjudication.py --phase adjudicate --out "$OUT" \
  --members "$W/arms" --viral-hits "$W/h_viral_shuffled.tsv" \
  --cellular-hits "$W/h_sprot_nonviral_shuffled.tsv" \
  --subject-cellular-hits "$W/h_subject_cellular.tsv" --seed 1 --arm shuffled

# ---- 6. the C2 family channel, on three populations. Each pass carries its OWN
#         dinucleotide-shuffled null, from the shared module: an imported threshold that
#         has not been checked on this population is an assumption, and
#         results/structure_sort/ is the precedent where one failed to transport.
#         The negative arm's membership and the shared arm's are both written by step 5.
for arm in hapax_only_weak negative_matched shared_calls; do
  python3 -I experiments/tool_adjudication.py --phase families --out "$W/fam_$arm" \
    --hmm "$S/Pfam-A.hmm" --family-contigs "$OUT/$arm.txt" --threads 4 --seed 1
  cp "$W/fam_$arm/families_1.json" "$OUT/families_${arm}_s1.json"
done

# ---- 7. the tables. Generated from the committed files, never typed.
python3 -I experiments/tool_adjudication_tables.py --out "$OUT/TABLES.md"
