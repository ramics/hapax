#!/usr/bin/env bash
# Every invocation behind results/false_call_cut/, in order.
#
# WHY THIS FILE EXISTS. `experiments/viral_calls_run.sh` records the staging for
# results/bench_matched/ and results/region_contest/ but names several per-arm hit tables
# (`m_<index>_<arm>.tsv`) that nothing in it writes - they were made by hand, and
# reproducing that run started by working out what they had to be. Everything here is
# written by a line in this file, and both the baseline and the arms read the WHOLE-LIBRARY
# search table with the arm's member list deciding the denominator, so no arm can differ
# from another by which subset was searched.
#
# WHAT IT NEEDS STAGED, with the counts that confirm the right release:
#   * DIAMOND 2.1.10 (TOOLS.md's pin).
#   * RefSeq viral `viral.1.protein.faa.gz`, 722,823 proteins.
#   * UniProt Swiss-Prot `uniprot_sprot.fasta.gz`, 576,073 sequences; the non-viral filter
#     keeps 557,962 and drops 18,111, which is how you know it is the same release.
#   * NCBI `taxdump.tar.gz` - nodes.dmp - for the Kraken2 arm's split AND for the UniRef
#     lineage filter.
#   * UniRef50 `uniref50.fasta.gz`, 9.18 GB, for the wide comparator of arm A.
#   * The twelve ladder genomes and their CDS translations by efetch: 12 and 157 records,
#     both matching results/opensource_bench/arms_manifest_s1.json.
#
# THE ARMS AND THE DECISION RULE ARE PRE-DECLARED in experiments/false_call_cut.json,
# committed before any of this ran.
set -euo pipefail
S=${STAGE:-/home/user/stage}
W=${WORK:-/home/user/wk}
HAPAX=${HAPAX:-/home/user/hapax}
cd "$HAPAX"
OF=$(python3 -c "import sys;sys.path.insert(0,'experiments');import search_hits;print(' '.join(search_hits.outfmt_args(diamond=True)))")

# ---- 0. the indexes. sprot_nonviral is rebuilt rather than reused so its two counts are
#         re-derived on this machine; uniref50_nonviral is new and is the whole of arm A.
# The filter was an inline heredoc here. It is `experiments/sprot_nonviral.py` now - one
# implementation, because the same filter was about to be copied into
# `experiments/prod_userdata.sh` and a second copy is the shape of the two bugs
# `experiments/SHARED.md` records. Same four words and the same counts: the committed
# results behind this directory were produced by the inline version, and the module raises
# below MIN_KEPT where the heredoc would have written a small index quietly.
python3 -I experiments/sprot_nonviral.py --sprot "$S/uniprot_sprot.fasta.gz" \
  --out "$S/sprot_nonviral.fasta" --census "$S/sprot_nonviral_census.json"
for spec in "viral:$S/viral.1.protein.faa.gz" "sprot:$S/uniprot_sprot.fasta.gz" \
            "sprot_nonviral:$S/sprot_nonviral.fasta"; do
  "$S/diamond" makedb --in "${spec#*:}" -d "$S/${spec%%:*}" --quiet --threads 4
done
# The 9.18 GB release is filtered straight into makedb through a FIFO: a 7 GB intermediate
# would not fit beside the 30 GB index on this container's disk allowance.
rm -f "$S/uniref_nv.fifo" && mkfifo "$S/uniref_nv.fifo"
python3 -I experiments/uniref_nonviral.py --uniref "$S/uniref50.fasta.gz" \
  --nodes-dmp "$S/taxdump/nodes.dmp" --out "$S/uniref_nv.fifo" \
  --census "$S/uniref50_nonviral_census.json" &
FPID=$!
"$S/diamond" makedb --in "$S/uniref_nv.fifo" -d "$S/uniref50_nonviral" --threads 4
wait $FPID
# The half the filter DROPS is arm A's control. Searched and concatenated onto the kept
# half's hit table it is the UNFILTERED comparator as far as the contest can tell - the
# contest reads the best overlapping bitscore and the best of two unions is the union's best
# - so the control costs one small index instead of a second 30 GB one. A control that could
# not be afforded is a control that does not exist.
# IT IS AN UPPER BOUND, AND IN THE RIGHT DIRECTION: a genuinely unfiltered search at
# --max-target-seqs 25 would let viral clusters DISPLACE cellular ones out of the top 25,
# where the union keeps 25 of each. So the reconstruction gives the control at least as much
# to reject with as the real unfiltered index would, which makes a control that fires here a
# conservative demonstration rather than an overstated one.
python3 -I experiments/uniref_nonviral.py --uniref "$S/uniref50.fasta.gz" \
  --nodes-dmp "$S/taxdump/nodes.dmp" --out /dev/null \
  --out-viral "$S/uniref50_viralhalf.fasta" \
  --census "$S/uniref50_viralhalf_census.json"
"$S/diamond" makedb --in "$S/uniref50_viralhalf.fasta" -d "$S/uniref50_viralhalf" \
  --quiet --threads 4

# ---- 1. the arms, all from committed files. The background arms come out of the production
#         run's own removal evidence by the NUCLEOTIDE routes alone, so the protein route
#         under test can fire on both and the control can fail.
python3 -I experiments/opensource_bench.py --out "$W/arms" --seed 1
python3 -I experiments/opensource_bench.py --out "$W/arms" --panel "$W/panel.fa" \
  --seed 1 --rates extended
python3 -I - <<'PYEOF'
import sys
from pathlib import Path
sys.path.insert(0, "experiments")
import viral_call_arms as vca
W = Path("/home/user/wk")
arms, _ = vca.background_arms(vca.EVIDENCE)
seqs, name = {}, None
for line in (W / "arms/all.fa").open():
    if line.startswith(">"):
        name = line[1:].split()[0]; seqs[name] = []
    else:
        seqs[name].append(line.strip())
for arm, members in arms.items():
    (W / f"arms/members_{arm}.txt").write_text("\n".join(members) + "\n")
    with (W / f"arms/{arm}.fa").open("w") as h:
        for m in members:
            h.write(f">{m}\n{''.join(seqs[m])}\n")
    print(arm, len(members))
PYEOF

# ---- 2. the searches. One whole-library pass per index; the member lists decide the arms.
for db in viral sprot sprot_nonviral; do
  # shellcheck disable=SC2086
  "$S/diamond" blastx --db "$S/$db" --query "$W/arms/all.fa" --out "$W/h_all_$db.tsv" \
    --threads 4 $OF --max-target-seqs 25 --evalue 10 --sensitive --quiet
done
# The two UniRef passes are over the 5,795 contigs that have a viral HSP at the operating
# point, not over all 45,180. That is not a restriction on the rule: the contest consults a
# cellular hit only for a contig where a viral HSP already exists, so a cellular hit on any
# other contig is never read by anything. It takes the query from 28 Mnt to 4.2 Mnt, which is
# what makes a 30 GB comparator affordable in one container. The count 5,795 is the same
# "called before the contest" figure results/region_contest/ reports for the library, which
# is the check that the subset is the right one.
python3 -I - <<'PYEOF2'
import sys
from pathlib import Path
sys.path.insert(0, "experiments")
import region_contest as rc
W = Path("/home/user/wk")
viral = rc.read_hsps(W / "h_all_viral.tsv")
want = {n for n, hs in viral.items() if max(h["bits"] for h in hs) >= 50.0}
print("contigs with a viral hit at the operating point:", len(want))
with (W / "arms/all.fa").open() as src, (W / "contest_queries.fa").open("w") as dst:
    keep = False
    for line in src:
        if line.startswith(">"):
            keep = line[1:].split()[0] in want
        if keep:
            dst.write(line)
PYEOF2
for db in uniref50_nonviral uniref50_viralhalf; do
  # shellcheck disable=SC2086
  "$S/diamond" blastx --db "$S/$db" --query "$W/contest_queries.fa" \
    --out "$W/h_all_$db.tsv" --threads 4 $OF --max-target-seqs 25 --evalue 10 \
    --sensitive --quiet
done
for db in viral sprot sprot_nonviral uniref50_nonviral uniref50_viralhalf; do
  # shellcheck disable=SC2086
  "$S/diamond" blastx --db "$S/$db" --query "$W/arms/panel_ladder.fa" \
    --out "$W/h_panel_$db.tsv" --threads 4 $OF --max-target-seqs 25 --evalue 10 \
    --sensitive --quiet
  # shellcheck disable=SC2086
  "$S/diamond" blastx --db "$S/$db" --query results/holdout_cascade/holdout_contigs.fa \
    --out "$W/h_holdout_$db.tsv" --threads 4 $OF --max-target-seqs 25 --evalue 10 \
    --sensitive --quiet
done
# The held-out viral index: the ladder genomes' own proteins removed, so the ladder is read
# at a distance rather than against its own answer.
# The unfiltered comparator, reconstructed by union. See the note at the index build.
for a in all panel holdout; do
  cat "$W/h_${a}_uniref50_nonviral.tsv" "$W/h_${a}_uniref50_viralhalf.tsv" \
    > "$W/h_${a}_uniref50.tsv"
done

python3 -I experiments/opensource_bench_protein_tier.py \
  --work "$W/pt_work" --out "$W/pt_heldout" --db "$S/viral" --diamond "$S/diamond" \
  --threads 4 --seed 1 --index-fasta "$S/viral.1.protein.faa.gz" \
  --panel-cds-aa "$W/panel_cds_aa.fa" --arm panel="$W/arms/panel_ladder.fa"

# ---- 3. arm B's search, which is the one new SEARCH in this experiment: every viral subject
#         implicated anywhere on the arms, the panel or the holdout, searched full-length
#         against both cellular comparators. The subjects are extracted from the index's own
#         FASTA so the sequence the witness test reasons about is the sequence the call
#         named, not a re-fetch of it.
python3 -I experiments/witness_subjects.py \
  --viral-faa "$S/viral.1.protein.faa.gz" \
  --hits "$W/h_all_viral.tsv" --hits "$W/h_panel_viral.tsv" \
  --hits "$W/h_holdout_viral.tsv" --hits "$W/pt_heldout/hits_panel.tsv" \
  --out "$W/witness_subjects.faa" --census "$W/witness_subjects.json"
for db in sprot_nonviral uniref50_nonviral; do
  # shellcheck disable=SC2086
  "$S/diamond" blastp --db "$S/$db" --query "$W/witness_subjects.faa" \
    --out "$W/h_subj_$db.tsv" --threads 4 $OF --max-target-seqs 25 --evalue 10 \
    --sensitive --quiet
done

# ---- 4. the BASELINE, re-derived here rather than quoted: results/region_contest/'s rule at
#         its own production point, on this machine, against sprot_nonviral. If this does not
#         reproduce 1.56% and 0.07% the staging is wrong and nothing after it means anything.
python3 -I experiments/region_contest.py --out "$W/rc_baseline" --seed 1 \
  --members "$W/arms" \
  --viral-hits background_taxonomic="$W/h_all_viral.tsv" \
  --viral-hits background_rrna="$W/h_all_viral.tsv" \
  --cellular-hits background_taxonomic="$W/h_all_sprot_nonviral.tsv" \
  --cellular-hits background_rrna="$W/h_all_sprot_nonviral.tsv" \
  --control-cellular-hits background_taxonomic="$W/h_all_sprot.tsv" \
  --control-cellular-hits background_rrna="$W/h_all_sprot.tsv" \
  --arm-fasta background_taxonomic="$W/arms/background_taxonomic.fa" \
  --arm-fasta background_rrna="$W/arms/background_rrna.fa" \
  --panel-rows "$W/arms/panel_rows.tsv" \
  --panel-viral-hits "$W/h_panel_viral.tsv" \
  --panel-cellular-hits "$W/h_panel_sprot_nonviral.tsv" \
  --panel-control-cellular-hits "$W/h_panel_sprot.tsv" \
  --heldout-viral-hits "$W/pt_heldout/hits_panel.tsv"

# ---- 5. ARM A. No new code: the same module, the same production point, a comparator 60x
#         wider. --control-cellular-hits is UNFILTERED UniRef50, the arm that must be able to
#         cost sensitivity; if it does not, arm A's zero cost is a dead code path.
python3 -I experiments/region_contest.py --out "$W/rc_wide" --seed 1 \
  --members "$W/arms" --cellular-index uniref50_nonviral \
  --control-cellular-index uniref50 \
  --viral-hits background_taxonomic="$W/h_all_viral.tsv" \
  --viral-hits background_rrna="$W/h_all_viral.tsv" \
  --cellular-hits background_taxonomic="$W/h_all_uniref50_nonviral.tsv" \
  --cellular-hits background_rrna="$W/h_all_uniref50_nonviral.tsv" \
  --control-cellular-hits background_taxonomic="$W/h_all_uniref50.tsv" \
  --control-cellular-hits background_rrna="$W/h_all_uniref50.tsv" \
  --arm-fasta background_taxonomic="$W/arms/background_taxonomic.fa" \
  --arm-fasta background_rrna="$W/arms/background_rrna.fa" \
  --panel-rows "$W/arms/panel_rows.tsv" \
  --panel-viral-hits "$W/h_panel_viral.tsv" \
  --panel-cellular-hits "$W/h_panel_uniref50_nonviral.tsv" \
  --panel-control-cellular-hits "$W/h_panel_uniref50.tsv" \
  --heldout-viral-hits "$W/pt_heldout/hits_panel.tsv"

# ---- 5b. THE POSITIVE CONTROLS FOR THE LENGTH-DEPENDENT ARMS, which arm C needs and the
#          ladder cannot supply. Every ladder sequence is a whole published genome of 1,027
#          to 97,065 nt carrying many genes, so a corroboration requirement is nearly free
#          there by construction while the sequence this tool is pointed at is a 634 nt
#          contig carrying one. Three sets, each wrong in a different direction, all
#          reported: experiments/viral_positive_sets.py has the reasoning.
python3 -I experiments/viral_positive_sets.py --viral-hits "$W/h_all_viral.tsv" \
  --nodes-dmp "$S/taxdump/nodes.dmp" --library-fasta "$W/arms/all.fa" \
  --out "$W/arms" --census "$W/positive_sets.json"

# ---- 6. ARMS B, C, D, on top of the contest, against each comparator in turn. The
#         withheld genome is passed on every pass: it is the kill switch, and an arm that
#         rejects it is a negative result whatever the background arms say.
for cmp in sprot_nonviral uniref50_nonviral; do
  python3 -I experiments/false_call_cut.py --out "$W/fcc_$cmp" --seed 1 \
    --members "$W/arms" --cellular-index "$cmp" \
    --viral-hits background_taxonomic="$W/h_all_viral.tsv" \
    --viral-hits background_rrna="$W/h_all_viral.tsv" \
    --viral-hits kraken2_viral="$W/h_all_viral.tsv" \
    --viral-hits near_reference_viral="$W/h_all_viral.tsv" \
    --viral-hits near_reference_viral_clean="$W/h_all_viral.tsv" \
    --cellular-hits background_taxonomic="$W/h_all_$cmp.tsv" \
    --cellular-hits background_rrna="$W/h_all_$cmp.tsv" \
    --cellular-hits kraken2_viral="$W/h_all_$cmp.tsv" \
    --cellular-hits near_reference_viral="$W/h_all_$cmp.tsv" \
    --cellular-hits near_reference_viral_clean="$W/h_all_$cmp.tsv" \
    --arm-fasta background_taxonomic="$W/arms/background_taxonomic.fa" \
    --arm-fasta background_rrna="$W/arms/background_rrna.fa" \
    --arm-fasta kraken2_viral="$W/arms/kraken2_viral.fa" \
    --arm-fasta near_reference_viral="$W/arms/near_reference_viral.fa" \
    --arm-fasta near_reference_viral_clean="$W/arms/near_reference_viral_clean.fa" \
    --subject-cellular-hits "$W/h_subj_$cmp.tsv" \
    --panel-rows "$W/arms/panel_rows.tsv" --panel-fasta "$W/arms/panel_ladder.fa" \
    --panel-viral-hits "$W/h_panel_viral.tsv" \
    --panel-cellular-hits "$W/h_panel_$cmp.tsv" \
    --heldout-viral-hits "$W/pt_heldout/hits_panel.tsv" \
    --holdout-viral-hits "$W/h_holdout_viral.tsv" \
    --holdout-cellular-hits "$W/h_holdout_$cmp.tsv" \
    --holdout-fasta results/holdout_cascade/holdout_contigs.fa
done

# ---- 7. what the survivors ARE. Not a cut: the census that says how much of the residue is
#         error at all, by the viral subject's own description and by contig length.
python3 -I experiments/survivor_census.py --out results/false_call_cut --seed 1 \
  --subject-cellular-hits "$W/h_subj_uniref50_nonviral.tsv" \
  --viral-faa "$S/viral.1.protein.faa.gz" \
  --viral-hits "$W/h_all_viral.tsv" \
  --cellular-hits sprot_nonviral="$W/h_all_sprot_nonviral.tsv" \
  --cellular-hits uniref50_nonviral="$W/h_all_uniref50_nonviral.tsv" \
  --members "$W/arms/members_background_taxonomic.txt" \
  --arm-fasta "$W/arms/background_taxonomic.fa"

# ---- 8. the whole production assembly, so the change to the 1,133 surviving library calls
#         is on the record rather than inferred from the arms. BOTH comparators, and the
#         sprot_nonviral one is the number that means anything: 1,133 is the figure
#         results/region_contest/ shipped, so a library count against any other comparator
#         is not comparable to it. The wide one is kept beside it because arm A's library
#         count is the other half of SPEC §11.22's exchange rate.
for cmp in sprot_nonviral uniref50_nonviral; do
  python3 -I experiments/false_call_cut.py --out "$W/fcc_library_$cmp" --seed 1 \
    --members "$W/arms" --cellular-index "$cmp" \
    --viral-hits all="$W/h_all_viral.tsv" \
    --cellular-hits all="$W/h_all_$cmp.tsv" \
    --arm-fasta all="$W/arms/all.fa" \
    --subject-cellular-hits "$W/h_subj_$cmp.tsv"
done

# ---- 9. what gets committed, copied by this script rather than by hand so the committed
#         file and the run that produced it cannot come apart. The per-arm kept/lost row
#         dumps stay in the work directory: they are run_rows.py's audit trail, several
#         thousand contig names, and the census is the summary of them that belongs in git.
for n in sprot_nonviral uniref50_nonviral; do
  cp "$W/fcc_$n/false_call_cut_s1.json" \
     "results/false_call_cut/false_call_cut_${n}_s1.json"
  cp "$W/fcc_library_$n/false_call_cut_s1.json" \
     "results/false_call_cut/false_call_cut_library_${n}_s1.json"
done
cp "$W/rc_wide/region_contest_s1.json" \
   results/false_call_cut/region_contest_wide_s1.json
cp "$W/rc_baseline/region_contest_s1.json" \
   results/false_call_cut/region_contest_reproduced_s1.json
cp "$W/positive_sets.json" results/false_call_cut/positive_sets.json

# ---- 10. the tables, generated from exactly those files.
python3 -I experiments/false_call_cut_tables.py \
  --run sprot_nonviral=results/false_call_cut/false_call_cut_sprot_nonviral_s1.json \
  --run uniref50_nonviral=results/false_call_cut/false_call_cut_uniref50_nonviral_s1.json \
  --positives results/false_call_cut/positive_sets.json \
  --census results/false_call_cut/survivor_census_s1.json \
  --wide-contest results/false_call_cut/region_contest_wide_s1.json \
  --out results/false_call_cut/TABLES.md
