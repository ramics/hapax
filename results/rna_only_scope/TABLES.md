# The RNA-only scope, priced

Generated from `rna_only_scope_s1.json` by `experiments/rna_only_scope_tables.py`. Declaration `rna_only_scope.json`, sha256 `5093a96afde0a77d…`. Seed 1, index `r222`, operating bitscore 50, production point overlap 0.5 / margin 0.0 bits.

## 1. The cascade, reproduced before anything new is computed

| arm | asked | protein tier | contest | after the witness | after the gate | rate |
|---|---:|---:|---:|---:|---:|---:|
| plasmid fragments (negative) | 995 | 377 | 188 | 137 | 107 | 10.75% |
| RNA, 1,500 nt | 365 | 365 | 365 | 365 | 365 | 100.00% |
| RNA, full length | 365 | 365 | 365 | 365 | 365 | 100.00% |
| dsDNA phage, 1,500 nt | 400 | 260 | 245 | 238 | 236 | 59.00% |
| post-snapshot whole genomes | 934 | 911 | 911 | 910 | 910 | 97.43% |
| plasmid, shuffled | 995 | 0 | 0 | 0 | 0 | 0.00% |
| RNA 1,500 nt, shuffled | 365 | 0 | 0 | 0 | 0 | 0.00% |

The `nonrefseq_RNA_b1500` row is new: the committed RNA numbers are all full length, so the recall at the unit the plasmid negatives are measured on did not exist before this run.

* plasmid fragments (negative): **4.42%** of queries have a ≥95% identity protein over ≥50 aligned residues in the index.
* RNA, 1,500 nt: **86.30%** of queries have a ≥95% identity protein over ≥50 aligned residues in the index.
* RNA, full length: **88.77%** of queries have a ≥95% identity protein over ≥50 aligned residues in the index.
* dsDNA phage, 1,500 nt: **7.00%** of queries have a ≥95% identity protein over ≥50 aligned residues in the index.
* post-snapshot whole genomes: **29.98%** of queries have a ≥95% identity protein over ≥50 aligned residues in the index.

## 2. The scope rule, every declared form

| rule | plasmid fragments (negative) | RNA, 1,500 nt | RNA, full length | dsDNA phage, 1,500 nt | post-snapshot whole genomes |
|---|---|---|---|---|---|
| `the shipped cascade` | 107/995 (10.75%) | 365/365 (100.00%) | 365/365 (100.00%) | 236/400 (59.00%) | 910/934 (97.43%) |
| `N_riboviria_any_surviving_row` | 0/995 (0.00%) | 365/365 (100.00%) | 365/365 (100.00%) | 0/400 (0.00%) | 347/934 (37.15%) |
| `N_scope_any_surviving_row` | 0/995 (0.00%) | 365/365 (100.00%) | 365/365 (100.00%) | 0/400 (0.00%) | 340/934 (36.40%) |
| `N_strict_the_winning_row` | 0/995 (0.00%) | 365/365 (100.00%) | 365/365 (100.00%) | 0/400 (0.00%) | 337/934 (36.08%) |
| `R_rdrp_narrow` | 0/995 (0.00%) | 0/365 (0.00%) | 0/365 (0.00%) | 0/400 (0.00%) | 252/934 (26.98%) |
| `R_rdrp_narrow_amended_POST_HOC` | 0/995 (0.00%) | 275/365 (75.34%) | 365/365 (100.00%) | 0/400 (0.00%) | 310/934 (33.19%) |
| `R_rdrp_wide` | 0/995 (0.00%) | 29/365 (7.95%) | 56/365 (15.34%) | 1/400 (0.25%) | 397/934 (42.51%) |

On the adjudicable stratum of the plasmid set, the shipped cascade reads **7.52%** and every scope form reads **0.00%**.

On the 50 RNA fragments with **no** near-exact relative in the index, the scope rule reads 50 of 50 (100.00%).

`D_refuse_dna_only` is not in this table. It is the exact negation of `N_scope_any_surviving_row` over the same rows, so it is that row restated; the declaration says so in advance.

## 3. The deciding control: the DNA arm must collapse

dsDNA phage calls **236 → 0**, 100.00% of them. Fires: **True**.

## 4. The label table

10585 distinct subject proteins, 99.8677% resolved to a lineage against a declared floor of 99%.

| class | subjects |
|---|---:|
| `dna` | 7353 |
| `rna` | 3153 |
| `reverse_transcribing` | 65 |
| `unresolved` | 14 |

| arm | class of the subject the call rests on |
|---|---|
| plasmid fragments (negative) | dna 107 |
| RNA, 1,500 nt | rna 365 |
| RNA, full length | rna 365 |
| dsDNA phage, 1,500 nt | dna 235, unresolved 1 |
| post-snapshot whole genomes | dna 566, rna 337, reverse_transcribing 7 |

## 5. Two instruments on the same 160 records

160 panel genomes, **7 disagreements** between the LOCUS molecule word the panel was selected with and the taxonomy lineage the scope rule uses.

| record | molecule word | lineage |
|---|---|---|
| `NC_001557.1` | RNA | `reverse_transcribing` |
| `NC_031326.1` | RNA | `reverse_transcribing` |
| `NC_038379.1` | RNA | `reverse_transcribing` |
| `NC_043167.1` | DNA | `rna` |
| `NC_043430.1` | RNA | `reverse_transcribing` |
| `NC_043683.1` | DNA | `rna` |
| `NC_055056.1` | DNA | `rna` |

Lineage census: dna 75, reverse_transcribing 6, rna 79. Molecule word: DNA 80, RNA 80.

## 6. AUROC: RNA positives against the plasmid negatives

**nonrefseq_RNA**

| score | AUROC | bootstrap 2.5–97.5 | with the scope rule | threshold at <1% plasmid | recall there |
|---|---:|---|---:|---:|---:|
| `R1_bits` | 0.9997 | 0.9993–0.9999 | 1.0000 | 431.0 | 98.36% |
| `R2_pident` | 0.9939 | 0.9906–0.9966 | 1.0000 | 97.8 | 84.11% |
| `R3_bits_per_aln_aa` | 0.9941 | 0.9911–0.9966 | 1.0000 | 1.9444 | 85.21% |
| `R4_contest_margin` | 0.9997 | 0.9994–0.9999 | 1.0000 | 361.0 | 100.00% |

**nonrefseq_RNA_b1500**

| score | AUROC | bootstrap 2.5–97.5 | with the scope rule | threshold at <1% plasmid | recall there |
|---|---:|---|---:|---:|---:|
| `R1_bits` | 0.9957 | 0.9928–0.9979 | 1.0000 | 396.0 | 86.30% |
| `R2_pident` | 0.9936 | 0.9905–0.9964 | 1.0000 | 98.2 | 83.29% |
| `R3_bits_per_aln_aa` | 0.9928 | 0.9892–0.9959 | 1.0000 | 1.9428 | 82.74% |
| `R4_contest_margin` | 0.9964 | 0.9937–0.9984 | 1.0000 | 343.0 | 93.15% |

## 7. geNomad, at a matched unit

| arm | geNomad called | rate | marker set |
|---|---:|---:|---|
| neg_plasmid_b1500 | 6/995 | 0.60% | `reduced_42098` |
| nonrefseq_RNA | 365/365 | 100.00% | `reduced_42098` |
| nonrefseq_RNA_b1500 | 333/365 | 91.23% | `reduced_42098` |

geNomad's own committed arm results from results/public_bench/. Its RNA side needed no new run; what was missing was hapax's, because the committed hapax RNA numbers are FULL LENGTH and this run adds the 1,500 nt arm the plasmid negatives are measured on.

## 8. The random null

| positive arm | pool | removed in total | cost on the positive arm | draws at or below | reads as a random cut |
|---|---:|---:|---:|---:|---|
| nonrefseq_RNA | 472 | 107 | 0 | 0 of 2000 | False |
| nonrefseq_RNA_b1500 | 472 | 107 | 0 | 0 of 2000 | False |

## 9. The RdRp arm, and the word that killed it

Declared: `rna-dependent rna polymerase`, `rna dependent rna polymerase`, `rdrp`. What RefSeq actually writes: **RNA-directed RNA polymerase**. Added post hoc: `rna-directed rna polymerase`, `rna directed rna polymerase`.

Every manifest pins experiments/rna_only_scope.json by sha256, so editing it would break the link between the pre-registration and the runs that cite it. the declared arm's number stands as measured and the corrected arm is labelled post_hoc wherever it appears.

| arm | distinct products of the called subject | commonest | share naming a polymerase (declared list) | (amended list) |
|---|---:|---|---:|---:|
| neg_plasmid_b1500 | 87 | 7× para-like partition protein, 4× transcriptional repressor, 3× transcriptional regulator | 0.00% | 0.00% |
| nonrefseq_RNA | 3 | 354× rna-directed rna polymerase, 6× rna-directed rna polymerase, partial, 5× maturation protein | 0.00% | 98.63% |
| nonrefseq_RNA_b1500 | 8 | 217× rna-directed rna polymerase, 132× maturation protein, 5× coat protein | 0.00% | 60.55% |

## 10. Distance: does the scope rule charge divergence?

Index proteins removed per tier: `none` 0, `self` 8,502, `id50` 58,358, `id35` 110,851, `id25` 166,984.

**panel_fragments**

| tier | genomes called | in scope | RNA called | RNA in scope | RNA retention | DNA called | DNA in scope |
|---|---:|---:|---:|---:|---:|---:|---:|
| `none` | 154 | 77 | 76 | 76 | 100.00% | 78 | 1 |
| `self` | 148 | 75 | 74 | 74 | 100.00% | 74 | 1 |
| `id50` | 147 | 75 | 74 | 74 | 100.00% | 73 | 1 |
| `id35` | 144 | 74 | 73 | 73 | 100.00% | 71 | 1 |
| `id25` | 115 | 55 | 57 | 54 | 94.74% | 58 | 1 |

**panel_genomes** — reproduces `results/mobile_gate_distant/gate.json`'s shipped-route column exactly: 160/152/149/145/116.

| tier | genomes called | in scope | RNA called | RNA in scope | RNA retention | DNA called | DNA in scope |
|---|---:|---:|---:|---:|---:|---:|---:|
| `none` | 160 | 82 | 79 | 79 | 100.00% | 81 | 3 |
| `self` | 152 | 77 | 74 | 74 | 100.00% | 78 | 3 |
| `id50` | 149 | 77 | 74 | 74 | 100.00% | 75 | 3 |
| `id35` | 145 | 75 | 73 | 73 | 100.00% | 72 | 2 |
| `id25` | 116 | 57 | 55 | 55 | 100.00% | 61 | 2 |

**shuffled_s1**

| tier | genomes called | in scope | RNA called | RNA in scope | RNA retention | DNA called | DNA in scope |
|---|---:|---:|---:|---:|---:|---:|---:|
| `none` | 0 | 0 | 0 | 0 | — | 0 | 0 |
| `self` | 0 | 0 | 0 | 0 | — | 0 | 0 |
| `id50` | 0 | 0 | 0 | 0 | — | 0 | 0 |
| `id35` | 0 | 0 | 0 | 0 | — | 0 | 0 |
| `id25` | 0 | 0 | 0 | 0 | — | 0 | 0 |

The RNA/DNA split of the queries is the **lineage**, the same instrument the rule uses on the subject side. The DNA column's non-zero `in scope` cells are the records §5 names: molecule word DNA, lineage Orthornavirae.

## 11. The scope census on a real sample

Read from `results/prod_SRR34217566/run_s1/removal_evidence.tsv` (sha256 `87320731db70ccae…`) and `results/tool_adjudication/hapax_shipped_calls.txt` (742 calls).

| population | n | RNA | reverse-transcribing | DNA | unresolved | in scope |
|---|---:|---:|---:|---:|---:|---:|
| every contig with a viral protein row | 5804 | 275 | 102 | 5426 | 1 | 4.74% |
| the calls the false-call gates kept | 742 | 257 | 98 | 386 | 1 | 34.64% |

This is the share of the run's VIRAL CALLS that is in scope, not the share of the sample. It says nothing about how much RNA virus is present and unidentified, and nothing about what an RNA-only tool would false-call on this library's cellular background - that negative is this sample's own named background, which is not re-stageable in a container (data/ is gitignored, SRA unreachable).

## 12. Provenance

| field | value |
|---|---|
| `code_sha256` | `fdb5cafe82c6e673` |
| `git_sha` | `58ceec7237a581d90033e48bf5c60a0d8f92e3a3` |
| `git_sha_source` | `repo` |
| `modules_sha256` | `{'experiments/berlin_io.py': '2357f8fa390b9b2a', 'experiments/codon_assembler/experiments/common.py': '4fe666dfe8bc5766', 'experiments/distant_range.py': 'bac6840b7e548e90', 'experiments/dna_arm.py': '5264268c497e711f', 'experiments/false_call_cut.py': '0776f56faec90e39', 'experiments/library_facts.py': '057c46d53c7a3abd', 'experiments/loud.py': 'f4092b57016034c2', 'experiments/matched_specificity.py': 'fa76e1cdd6a0ff61', 'experiments/opensource_bench.py': '7d82ec47f0c5e3c4', 'experiments/opensource_bench_protein_tier.py': '866440ecc2a6bd73', 'experiments/opensource_bench_report.py': 'd52e87c11cfd6e87', 'experiments/plasmid_below_one.py': 'aadec0352bdb9c19', 'experiments/plasmid_calls.py': 'd034f7973ce32551', 'experiments/provenance.py': '392798d6f6b2b2f4', 'experiments/reference_classes.py': '703ce8eaee3ad9ad', 'experiments/region_contest.py': '34e7bbb1e683e68a', 'experiments/residue_report.py': '2000082e2ec24120', 'experiments/search_hits.py': 'bf8df74ed64dbe91', 'experiments/shuffle_control.py': '1185d0c48296a803', 'experiments/spike_holdout.py': 'edb9fe7af6a5d06c', 'experiments/subtract_known.py': '8fe97eb5c6c50170', 'experiments/viral_call_arms.py': '218fcf23e4717b64'}` |
| `script_sha256` | `e1a25ef64db65383` |
| `tree_dirty` | `False` |

* release catalogue `/home/user/stage/work/viral_r222.tsv` sha256 `13d5c085a87c18c2…`
* release catalogue `/home/user/stage/work/viral_r238.tsv` sha256 `0d0b66d3c7a64792…`
* taxdump `nodes.dmp` sha256 `c64339c4d334eafd…`

