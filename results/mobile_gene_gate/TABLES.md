# Generated tables

Every number here comes from the manifests beside this file, through
`experiments/mobile_gene_gate_tables.py`. Nothing is typed.

## 1. The family set

Pfam-A release, sha256 `277356d1ceeba7ed`, 53,275 models.

| set | families |
|---|---:|
| `mobile_strict_unaudited` | 299 |
| `mobile_strict` | 282 |
| `mobile_core` | 271 |
| `mobile_strict_no_retro` | 275 |
| `mobile_wide` | 483 |
| `virion` | 465 |

Families selected by both the mobile and the virion word lists: **0**.
Audit drops: 17 (`5_3_exonuc_N`, `Brme1`, `CbiA`, `Glyco_hydro_100`, `Glyco_hydro_68`, `Gmx_para_CXXCG`, `MukB_C`, `PMEI`, `PabTrmU54_TRAM_dom`, `ParA`, `RTT105`, `RTT107_BRCT_5`, `RTT107_BRCT_6`, `TRAM`, `TRAM_2`, `TRAM_LAG1_CLN8`, `UBE4_N`).

## 2. Every population, at the declared production point

`S_mobile_strict_Hsubject`: the winning subject carries a strict mobile-element family at Pfam's own gathering cutoff, and no other surviving row on the contig names a virion-carrying subject.

| population | asked | protein tier | contest | shipped route | the gate removes |
|---|---:|---:|---:|---:|---:|
| `neg_plasmid_b1500` (plasmid) | 995 | 377 | 188 | 137 | 30 |
| `nonrefseq_dsDNAphage_b1500` (plasmid) | 400 | 260 | 245 | 238 | 2 |
| `nonrefseq_dsDNAphage_b1500_shuffled` (plasmid) | 399 | 0 | 0 | 0 | 0 |
| `nonrefseq_RNA` (plasmid) | 365 | 365 | 365 | 365 | 0 |
| `nonrefseq_RNA_shuffled` (plasmid) | 365 | 0 | 0 | 0 | 0 |
| `timesplit_whole` (timesplit) | 934 | 911 | 911 | 910 | 1 |
| `timesplit_b1500` (timesplit) | 934 | 874 | 874 | 874 | 0 |
| `timesplit_whole` (r97) | 934 | 910 | 910 | 909 | 0 |
| `timesplit_b1500` (r97) | 934 | 863 | 862 | 861 | 0 |
| `library_contigs` (library) | 45,180 | 5,795 | 1,133 | 768 | 49 |

## 3. The plasmid arm by tier

The clean tier is `results/plasmid_ambiguity/tiers.tsv`: the stratum whose plasmid-only label is not in dispute.

| tier | shipped calls | the gate removes | the name test removes |
|---|---:|---:|---:|
| ambiguous | 19 | 3 | 3 |
| clean_either | 80 | 25 | 33 |
| clean_screened | 71 | 22 | 29 |
| clean_unscreened | 9 | 3 | 4 |
| likely_viral | 38 | 2 | 5 |

## 4. The whole grid on the plasmid arm and the phage arm

| arm | plasmid, of 137 | clean tier, of 80 | phage, of 238 | points per % phage |
|---|---:|---:|---:|---:|
| `D_name_test_on_the_same_calls` | 41 | 33 | 5 | 1.96 (41 of 137 for 5 of 238) |
| `Q_mobile_core_Hcontig` | 28 | 23 | 1 | 6.70 (28 of 137 for 1 of 238) |
| `Q_mobile_core_Hnone` | 28 | 23 | 2 | 3.35 (28 of 137 for 2 of 238) |
| `Q_mobile_core_Hsubject` | 27 | 23 | 1 | 6.46 (27 of 137 for 1 of 238) |
| `Q_mobile_strict_Hcontig` | 29 | 23 | 2 | 3.47 (29 of 137 for 2 of 238) |
| `Q_mobile_strict_Hnone` | 29 | 23 | 3 | 2.31 (29 of 137 for 3 of 238) |
| `Q_mobile_strict_Hsubject` | 28 | 23 | 2 | 3.35 (28 of 137 for 2 of 238) |
| `Q_mobile_strict_no_retro_Hcontig` | 29 | 23 | 2 | 3.47 (29 of 137 for 2 of 238) |
| `Q_mobile_strict_no_retro_Hnone` | 29 | 23 | 3 | 2.31 (29 of 137 for 3 of 238) |
| `Q_mobile_strict_no_retro_Hsubject` | 28 | 23 | 2 | 3.35 (28 of 137 for 2 of 238) |
| `Q_mobile_strict_unaudited_Hcontig` | 34 | 28 | 2 | 4.07 (34 of 137 for 2 of 238) |
| `Q_mobile_strict_unaudited_Hnone` | 34 | 28 | 3 | 2.71 (34 of 137 for 3 of 238) |
| `Q_mobile_strict_unaudited_Hsubject` | 33 | 28 | 2 | 3.95 (33 of 137 for 2 of 238) |
| `Q_mobile_wide_Hcontig` | 34 | 28 | 6 | 1.36 (34 of 137 for 6 of 238) |
| `Q_mobile_wide_Hnone` | 34 | 28 | 7 | 1.16 (34 of 137 for 7 of 238) |
| `Q_mobile_wide_Hsubject` | 33 | 28 | 6 | 1.32 (33 of 137 for 6 of 238) |
| `S_and_Q_mobile_core_Hcontig` | 27 | 22 | 0 | 2.71 pts / 0 lost (no ratio) (27 of 137 for 0 of 238) |
| `S_and_Q_mobile_core_Hnone` | 27 | 22 | 1 | 6.46 (27 of 137 for 1 of 238) |
| `S_and_Q_mobile_core_Hsubject` | 26 | 22 | 0 | 2.61 pts / 0 lost (no ratio) (26 of 137 for 0 of 238) |
| `S_and_Q_mobile_strict_Hcontig` | 28 | 22 | 1 | 6.70 (28 of 137 for 1 of 238) |
| `S_and_Q_mobile_strict_Hnone` | 28 | 22 | 2 | 3.35 (28 of 137 for 2 of 238) |
| `S_and_Q_mobile_strict_Hsubject` | 27 | 22 | 1 | 6.46 (27 of 137 for 1 of 238) |
| `S_and_Q_mobile_strict_no_retro_Hcontig` | 28 | 22 | 1 | 6.70 (28 of 137 for 1 of 238) |
| `S_and_Q_mobile_strict_no_retro_Hnone` | 28 | 22 | 2 | 3.35 (28 of 137 for 2 of 238) |
| `S_and_Q_mobile_strict_no_retro_Hsubject` | 27 | 22 | 1 | 6.46 (27 of 137 for 1 of 238) |
| `S_and_Q_mobile_strict_unaudited_Hcontig` | 33 | 27 | 1 | 7.89 (33 of 137 for 1 of 238) |
| `S_and_Q_mobile_strict_unaudited_Hnone` | 33 | 27 | 2 | 3.95 (33 of 137 for 2 of 238) |
| `S_and_Q_mobile_strict_unaudited_Hsubject` | 32 | 27 | 1 | 7.65 (32 of 137 for 1 of 238) |
| `S_and_Q_mobile_wide_Hcontig` | 33 | 27 | 4 | 1.97 (33 of 137 for 4 of 238) |
| `S_and_Q_mobile_wide_Hnone` | 33 | 27 | 5 | 1.58 (33 of 137 for 5 of 238) |
| `S_and_Q_mobile_wide_Hsubject` | 32 | 27 | 4 | 1.91 (32 of 137 for 4 of 238) |
| `S_mobile_core_Hcontig` | 30 | 25 | 1 | 7.18 (30 of 137 for 1 of 238) |
| `S_mobile_core_Hnone` | 30 | 25 | 2 | 3.59 (30 of 137 for 2 of 238) |
| `S_mobile_core_Hsubject` | 29 | 25 | 1 | 6.94 (29 of 137 for 1 of 238) |
| `S_mobile_strict_Hcontig` | 31 | 25 | 2 | 3.71 (31 of 137 for 2 of 238) |
| `S_mobile_strict_Hnone` | 31 | 25 | 3 | 2.47 (31 of 137 for 3 of 238) |
| `S_mobile_strict_Hsubject` **(production point)** | 30 | 25 | 2 | 3.59 (30 of 137 for 2 of 238) |
| `S_mobile_strict_no_retro_Hcontig` | 31 | 25 | 2 | 3.71 (31 of 137 for 2 of 238) |
| `S_mobile_strict_no_retro_Hnone` | 31 | 25 | 3 | 2.47 (31 of 137 for 3 of 238) |
| `S_mobile_strict_no_retro_Hsubject` | 30 | 25 | 2 | 3.59 (30 of 137 for 2 of 238) |
| `S_mobile_strict_unaudited_Hcontig` | 38 | 32 | 2 | 4.54 (38 of 137 for 2 of 238) |
| `S_mobile_strict_unaudited_Hnone` | 38 | 32 | 3 | 3.03 (38 of 137 for 3 of 238) |
| `S_mobile_strict_unaudited_Hsubject` | 37 | 32 | 2 | 4.43 (37 of 137 for 2 of 238) |
| `S_mobile_wide_Hcontig` | 37 | 31 | 6 | 1.48 (37 of 137 for 6 of 238) |
| `S_mobile_wide_Hnone` | 37 | 31 | 7 | 1.26 (37 of 137 for 7 of 238) |
| `S_mobile_wide_Hsubject` | 36 | 31 | 6 | 1.44 (36 of 137 for 6 of 238) |
| `S_or_Q_mobile_core_Hcontig` | 31 | 26 | 2 | 3.71 (31 of 137 for 2 of 238) |
| `S_or_Q_mobile_core_Hnone` | 31 | 26 | 3 | 2.47 (31 of 137 for 3 of 238) |
| `S_or_Q_mobile_core_Hsubject` | 30 | 26 | 2 | 3.59 (30 of 137 for 2 of 238) |
| `S_or_Q_mobile_strict_Hcontig` | 32 | 26 | 3 | 2.55 (32 of 137 for 3 of 238) |
| `S_or_Q_mobile_strict_Hnone` | 32 | 26 | 4 | 1.91 (32 of 137 for 4 of 238) |
| `S_or_Q_mobile_strict_Hsubject` | 31 | 26 | 3 | 2.47 (31 of 137 for 3 of 238) |
| `S_or_Q_mobile_strict_no_retro_Hcontig` | 32 | 26 | 3 | 2.55 (32 of 137 for 3 of 238) |
| `S_or_Q_mobile_strict_no_retro_Hnone` | 32 | 26 | 4 | 1.91 (32 of 137 for 4 of 238) |
| `S_or_Q_mobile_strict_no_retro_Hsubject` | 31 | 26 | 3 | 2.47 (31 of 137 for 3 of 238) |
| `S_or_Q_mobile_strict_unaudited_Hcontig` | 39 | 33 | 3 | 3.11 (39 of 137 for 3 of 238) |
| `S_or_Q_mobile_strict_unaudited_Hnone` | 39 | 33 | 4 | 2.33 (39 of 137 for 4 of 238) |
| `S_or_Q_mobile_strict_unaudited_Hsubject` | 38 | 33 | 3 | 3.03 (38 of 137 for 3 of 238) |
| `S_or_Q_mobile_wide_Hcontig` | 38 | 32 | 8 | 1.14 (38 of 137 for 8 of 238) |
| `S_or_Q_mobile_wide_Hnone` | 38 | 32 | 9 | 1.01 (38 of 137 for 9 of 238) |
| `S_or_Q_mobile_wide_Hsubject` | 37 | 32 | 8 | 1.11 (37 of 137 for 8 of 238) |

## 5. Against what is already shipped, on the 188 contest survivors

| rule | removes, of 188 | phage lost, of 245 | points per % phage |
|---|---:|---:|---:|
| the subject witness, as it ships | 51 | 7 | 1.79 |
| arm D, the name test (published) | 70 | 6 | 2.87 |
| the gate, `S_mobile_strict_Hsubject` | 58 | 4 | 3.57 |
| the gate, `S_mobile_strict_Hnone` | 59 | 5 | 2.91 |
| the gate, `S_mobile_wide_Hsubject` | 66 | 8 | 2.03 |

F7, the overlap with the witness: {"the_witness_removes": 51, "the_gate_before_the_witness_removes": 58, "both_remove": 28, "the_gate_alone_and_not_the_witness": 30}

## 6. P2: does a profile reach what a description does not?

| | calls of 137 |
|---|---:|
| both | 30 |
| name only | 11 |
| family only | 1 |
| neither | 95 |

## 7. The controls

| control | what it reads |
|---|---|
| C1, the virion instrument on the winning subjects | 55 of 238 phage calls against 6 of 137 plasmid calls |
| C2, the mobile set on the winning subjects | 31 of 137 plasmid calls against 3 of 238 phage calls |
| C6, the size-matched random gate across the two arms | removing 32 calls at random from the pooled 375 costs 14-26 phage calls over 200 draws (expected 20.31); the gate costs 2, and 0 draws are at or below it |
| C7, the mirror (refuse on a virion family) | 55 of 238 phage calls against 6 of 137 plasmid calls |

## 8. F3: the gate against the identity of the winning HSP

| population | 0-30 | 30-50 | 50-70 | 70-90 | 90-101 |
|---|---:|---:|---:|---:|---:|
| `neg_plasmid_b1500` (plasmid) | 4/17 | 5/57 | 3/22 | 2/9 | 16/32 |
| `nonrefseq_dsDNAphage_b1500` (plasmid) | 0/28 | 2/130 | 0/39 | 0/16 | 0/25 |
| `nonrefseq_RNA` (plasmid) | 0/0 | 0/9 | 0/12 | 0/21 | 0/323 |
| `timesplit_whole` (timesplit) | 0/10 | 1/191 | 0/269 | 0/145 | 0/295 |
| `timesplit_b1500` (timesplit) | 0/35 | 0/198 | 0/232 | 0/116 | 0/293 |
| `timesplit_whole` (r97) | 0/14 | 0/243 | 0/246 | 0/148 | 0/258 |
| `timesplit_b1500` (r97) | 0/40 | 0/236 | 0/205 | 0/109 | 0/271 |
| `library_contigs` (library) | 5/53 | 21/424 | 12/170 | 7/52 | 4/69 |

